//! GMT planning counts bytes/fields without retaining lines or gene identifiers.
use anyhow::Result;
use rnaa_storage::Fence;
use std::io::{self, Read};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(in crate::corr::modules) struct PathwayShape {
    pub pathways: u128,
    pub tabs: u128,
    pub max_name: u128,
    pub max_members: u128,
}
#[derive(Default)]
struct Counter {
    stats: PathwayShape,
    nonblank: bool,
    name: u128,
    first: bool,
    tabs: u128,
}
impl Counter {
    fn new() -> Self {
        Self {
            first: true,
            ..Self::default()
        }
    }
    fn line_end(&mut self) {
        if self.nonblank {
            self.stats.pathways += 1;
            self.stats.max_name = self.stats.max_name.max(self.name);
            self.stats.max_members = self.stats.max_members.max(self.members());
        }
        self.nonblank = false;
        self.name = 0;
        self.first = true;
        self.tabs = 0;
    }
    fn members(&self) -> u128 {
        self.tabs.saturating_sub(1)
    }
    fn feed(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            if byte == b'\n' {
                self.line_end();
            } else {
                self.nonblank |= !byte.is_ascii_whitespace();
                if byte == b'\t' {
                    self.first = false;
                    self.stats.tabs += 1;
                    self.tabs += 1;
                } else if self.first {
                    self.name += 1;
                }
            }
        }
        if bytes.is_empty() {
            self.line_end();
        }
    }
}
pub(super) fn pathway_shape(mut input: impl Read, fence: &Fence<'_>) -> Result<PathwayShape> {
    let mut counter = Counter::new();
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        fence.poll()?;
        let count = input.read(&mut buffer)?;
        counter.feed(&buffer[..count]);
        if count == 0 {
            break;
        }
    }
    // Non-ASCII whitespace-only lines conservatively count as pathways here.
    Ok(counter.stats)
}
pub(in crate::corr::modules) struct BoundedPathways<R> {
    inner: R,
    counter: Counter,
    limit: PathwayShape,
}
impl<R> BoundedPathways<R> {
    pub(in crate::corr::modules) fn new(inner: R, limit: PathwayShape) -> Self {
        Self {
            inner,
            counter: Counter::new(),
            limit,
        }
    }
    pub(in crate::corr::modules) fn into_inner(self) -> R {
        self.inner
    }
}
impl<R: Read> Read for BoundedPathways<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        let count = self.inner.read(buffer)?;
        self.counter.feed(&buffer[..count]);
        let stats = self.counter.stats;
        if stats.tabs > self.limit.tabs
            || stats.pathways > self.limit.pathways
            || stats.max_name > self.limit.max_name
            || stats.max_members > self.limit.max_members
            || self.counter.nonblank
                && (self.counter.name > self.limit.max_name
                    || self.counter.members() > self.limit.max_members)
        {
            return Err(io::Error::other(
                "module pathways exceeded their admitted shape",
            ));
        }
        Ok(count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pathway_bounds_reject_added_fields_names_and_rows_before_delivery() -> Result<()> {
        let original = b"PATH\tsynthetic\tG0\tG1\nNEXT\tx\tG0\tG1\n";
        let shape = pathway_shape(original.as_slice(), &Fence::never())?;
        let mut text = Vec::new();
        BoundedPathways::new(original.as_slice(), shape).read_to_end(&mut text)?;
        assert_eq!(text, original);
        for input in [
            "LONGPATH\tsynthetic\tG0\tG1\nNEXT\tx\tG0\tG1\n",
            "PATH\tsynthetic\tG0\tG1\tG2\nNEXT\tx\tG0\n",
            "PATH\tsynthetic\tG0\tG1\nNEXT\tx\tG0\nLAST\tx\tG0\n",
        ] {
            assert!(
                BoundedPathways::new(input.as_bytes(), shape)
                    .read(&mut [0; 128])
                    .is_err()
            );
        }
        Ok(())
    }
}
