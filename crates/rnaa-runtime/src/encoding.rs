//! Bounded writes for ordinary streams and serializers that wrap I/O errors.
use crate::{
    Fence,
    error::{Condition, probe_io_error},
};
use anyhow::Result;
use std::{
    cell::Cell,
    io::{self, Write},
    rc::Rc,
};

const WINDOW: usize = 64 * 1024;
const INTERRUPTED: &str = "encoding interrupted";

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum WritePolicy {
    /// Allow partial writes at the budget boundary. Poll once per window.
    Streaming,
    /// Reject requests larger than the remaining allowance. Poll on every write.
    WholeRequest,
}

#[derive(Clone)]
pub struct OutputBudget {
    remaining: Rc<Cell<u64>>,
    label: &'static str,
}

impl OutputBudget {
    pub fn new(bytes: u64, label: &'static str) -> Self {
        Self {
            remaining: Rc::new(Cell::new(bytes)),
            label,
        }
    }

    pub fn writer_fenced<'a, W>(&self, inner: W, fence: &'a Fence<'a>) -> BudgetedOutput<'a, W> {
        BudgetedOutput::new(
            inner,
            Allowance::Shared(self.clone()),
            WritePolicy::Streaming,
            fence,
        )
    }
}

enum Allowance {
    Local(u64, &'static str),
    Shared(OutputBudget),
}

impl Allowance {
    fn remaining(&self) -> u64 {
        match self {
            Self::Local(bytes, _) => *bytes,
            Self::Shared(budget) => budget.remaining.get(),
        }
    }
}

pub struct BudgetedOutput<'a, W> {
    inner: W,
    fence: &'a Fence<'a>,
    allowance: Allowance,
    policy: WritePolicy,
    window: usize,
    failure: Option<anyhow::Error>,
}

/// Return the output and bytes written, or the original cancellation or limit error.
pub fn encode_fenced<'a, W: Write>(
    inner: W,
    limit: (u64, &'static str),
    policy: WritePolicy,
    fence: &'a Fence<'a>,
    encode: impl FnOnce(&mut BudgetedOutput<'a, W>) -> Result<()>,
) -> Result<(W, u64)> {
    let mut writer = BudgetedOutput::new(inner, Allowance::Local(limit.0, limit.1), policy, fence);
    let result = encode(&mut writer);
    if let Some(error) = writer.failure {
        return Err(error);
    }
    result?;
    Ok((writer.inner, limit.0 - writer.allowance.remaining()))
}

impl<'a, W> BudgetedOutput<'a, W> {
    fn new(inner: W, allowance: Allowance, policy: WritePolicy, fence: &'a Fence<'a>) -> Self {
        Self {
            inner,
            fence,
            allowance,
            policy,
            window: 0,
            failure: None,
        }
    }

    fn write_error(&mut self, error: anyhow::Error) -> io::Error {
        match self.allowance {
            Allowance::Shared(_) => probe_io_error(error),
            Allowance::Local(..) => {
                self.failure = Some(error);
                io::Error::other(INTERRUPTED)
            }
        }
    }

    fn checkpoint(&mut self) -> io::Result<()> {
        if self.failure.is_some() {
            return Err(io::Error::other(INTERRUPTED));
        }
        self.fence.poll().map_err(|error| self.write_error(error))?;
        self.window = WINDOW;
        Ok(())
    }
}

impl<W: Write> Write for BudgetedOutput<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let whole = self.policy == WritePolicy::WholeRequest;
        if !whole && bytes.is_empty() {
            return Ok(0);
        }
        if whole || self.window == 0 || self.failure.is_some() {
            self.checkpoint()?;
        }
        let remaining = self.allowance.remaining();
        if (whole && bytes.len() as u64 > remaining) || (remaining == 0 && !bytes.is_empty()) {
            let error = match &self.allowance {
                Allowance::Local(_, message) => Condition::ResourceRefused.with_message(message),
                Allowance::Shared(budget) => Condition::ResourceRefused.with_message(format_args!(
                    "{} output exceeded its reserved byte limit",
                    budget.label
                )),
            };
            return Err(self.write_error(error));
        }
        let count = (bytes.len().min(self.window) as u64).min(remaining) as usize;
        let written = self.inner.write(&bytes[..count])?;
        self.window -= written;
        let left = remaining - written as u64;
        match &mut self.allowance {
            Allowance::Local(bytes, _) => *bytes = left,
            Allowance::Shared(budget) => budget.remaining.set(left),
        }
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.checkpoint()?;
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::{Condition, condition};
    use anyhow::Result;
    use std::{
        sync::atomic::{AtomicUsize, Ordering},
        time::Duration,
    };
    #[test]
    fn tables_and_manifest_share_one_cap_and_large_writes_observe_cancellation() -> Result<()> {
        let budget = OutputBudget::new(5, "test");
        let first_fence = Fence::never();
        let mut first = budget.writer_fenced(Vec::new(), &first_fence);
        let mut second = budget.writer_fenced(Vec::new(), &first_fence);
        first.write_all(b"abc")?;
        let error = second.write_all(b"def").unwrap_err().into();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert_eq!(first.inner, b"abc");
        assert_eq!(second.inner, b"de");

        let mut whole = Vec::new();
        let error = encode_fenced(
            &mut whole,
            (5, "test"),
            WritePolicy::WholeRequest,
            &first_fence,
            |writer| Ok(writer.write_all(b"abcdef")?),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert!(whole.is_empty());

        struct ObservedOutput<'a>(&'a AtomicUsize);
        impl Write for ObservedOutput<'_> {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                self.0.fetch_add(bytes.len(), Ordering::Relaxed);
                Ok(bytes.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let bytes = AtomicUsize::new(0);
        let probe = || {
            if bytes.load(Ordering::Relaxed) != 0 {
                return Err(Condition::Cancelled.with_message("cancelled output"));
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let mut writer =
            OutputBudget::new(1024 * 1024, "test").writer_fenced(ObservedOutput(&bytes), &fence);
        let error = writer.write_all(&vec![0; 1024 * 1024]).unwrap_err();
        assert_eq!(condition(&error.into()), Some(Condition::Cancelled));
        assert_eq!(bytes.load(Ordering::Relaxed), 64 * 1024);
        Ok(())
    }
}
