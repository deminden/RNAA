use crate::Fence;
use anyhow::Result;
use std::{collections::BinaryHeap, io::Read};

/// Merge bounded runs of little-endian words. Priority must follow the order
/// within each run because the heap only sees the next word from each reader.
pub fn visit_sorted_words<K: Ord>(
    mut runs: Vec<(impl Read, u64)>,
    priority: impl Fn((u64, usize)) -> K,
    fence: &Fence<'_>,
    mut visit: impl FnMut(u64) -> Result<()>,
) -> Result<()> {
    fence.poll()?;
    let mut heads = BinaryHeap::with_capacity(runs.len());
    for (index, run) in runs.iter_mut().enumerate() {
        if let Some(word) = next_word(run)? {
            heads.push((priority((word, index)), word, index));
        }
    }
    while let Some((_, word, index)) = heads.pop() {
        fence.check()?;
        visit(word)?;
        if let Some(word) = next_word(&mut runs[index])? {
            heads.push((priority((word, index)), word, index));
        }
    }
    fence.poll()
}

fn next_word((reader, remaining): &mut (impl Read, u64)) -> Result<Option<u64>> {
    if *remaining == 0 {
        return Ok(None);
    }
    let mut bytes = [0; 8];
    reader.read_exact(&mut bytes)?;
    *remaining -= 1;
    Ok(Some(u64::from_le_bytes(bytes)))
}
