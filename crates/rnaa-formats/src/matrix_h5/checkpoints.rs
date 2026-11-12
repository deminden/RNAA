//! Bound fence work by bytes and operations, including repeated short-row calls.
use anyhow::Result;
use std::sync::atomic::{AtomicU64, Ordering};

#[derive(Default)]
pub(super) struct Checkpoints {
    bytes: AtomicU64,
    operations: AtomicU64,
}
impl Checkpoints {
    pub fn advance(&self, bytes: u64, check: &impl Fn() -> Result<()>) -> Result<()> {
        let previous = self.bytes.fetch_add(bytes, Ordering::Relaxed);
        let operations = self.operations.fetch_add(1, Ordering::Relaxed);
        if operations.is_multiple_of(256)
            || previous / (64 * 1024) != previous.wrapping_add(bytes) / (64 * 1024)
        {
            check()?;
        }
        Ok(())
    }
}
