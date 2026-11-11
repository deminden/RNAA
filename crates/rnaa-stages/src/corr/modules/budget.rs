//! One future-write allowance shared by every module table and its manifest.
use anyhow::Result;
use std::{
    cell::Cell,
    io::{self, Write},
    rc::Rc,
};

#[derive(Clone)]
pub(super) struct OutputBudget(Rc<Cell<u64>>);
impl OutputBudget {
    pub(super) fn new(bytes: u64) -> Self {
        Self(Rc::new(Cell::new(bytes)))
    }
    pub(super) fn writer<'a, W>(
        &self,
        inner: W,
        check: &'a (dyn Fn() -> Result<()> + Sync),
    ) -> BudgetedOutput<'a, W> {
        BudgetedOutput {
            inner,
            budget: self.clone(),
            check,
            unchecked: 64 * 1024,
        }
    }
}
pub(super) struct BudgetedOutput<'a, W> {
    inner: W,
    budget: OutputBudget,
    check: &'a (dyn Fn() -> Result<()> + Sync),
    unchecked: usize,
}
impl<W: Write> Write for BudgetedOutput<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.is_empty() {
            return Ok(0);
        }
        if self.unchecked >= 64 * 1024 {
            (self.check)().map_err(|error| io::Error::other(format!("{error:#}")))?;
            self.unchecked = 0;
        }
        let remaining = self.budget.0.get();
        let limit = bytes
            .len()
            .min(64 * 1024)
            .min(remaining.min(usize::MAX as u64) as usize);
        if limit == 0 {
            return Err(io::Error::other(
                "module output exceeded its reserved byte limit",
            ));
        }
        let written = self.inner.write(&bytes[..limit])?;
        self.budget.0.set(remaining - written as u64);
        self.unchecked += written;
        Ok(written)
    }
    fn flush(&mut self) -> io::Result<()> {
        (self.check)().map_err(|error| io::Error::other(format!("{error:#}")))?;
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tables_and_manifest_share_one_cap_and_large_writes_observe_cancellation() -> Result<()> {
        let budget = OutputBudget::new(5);
        let check = || Ok(());
        let mut first = budget.writer(Vec::new(), &check);
        let mut second = budget.writer(Vec::new(), &check);
        first.write_all(b"abc")?;
        assert!(second.write_all(b"def").is_err());
        assert_eq!(first.inner, b"abc");
        assert_eq!(second.inner, b"de");
        let checks = std::sync::atomic::AtomicUsize::new(0);
        let check = || {
            if checks.fetch_add(1, std::sync::atomic::Ordering::Relaxed) == 1 {
                anyhow::bail!("cancelled output");
            }
            Ok(())
        };
        let mut writer = OutputBudget::new(1024 * 1024).writer(Vec::new(), &check);
        assert!(
            writer
                .write_all(&vec![0; 1024 * 1024])
                .unwrap_err()
                .to_string()
                .contains("cancelled output")
        );
        assert_eq!(writer.inner.len(), 64 * 1024);
        Ok(())
    }
}
