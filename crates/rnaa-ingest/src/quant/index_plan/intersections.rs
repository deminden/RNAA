//! Bound ordinary counting by the non-singleton intersections of index blocks.
use anyhow::Result;
use rnaa_storage::Fence;
use std::collections::BTreeSet;

pub(super) const MAX_CLASS_MEMBERS: usize = 64;
const MAX_STORED_MEMBERS: usize = 65_536;
const MAX_CLASSES: usize = 8192;
const MAX_COMPARISON_WORK: usize = 32 * 1024 * 1024;

#[derive(Default)]
pub(super) struct Intersections {
    classes: BTreeSet<Vec<u32>>,
    members: usize,
    work: usize,
    block: Vec<u32>,
}

impl Intersections {
    pub fn next_block(&mut self) -> &mut Vec<u32> {
        self.block.clear();
        &mut self.block
    }

    /// False means the caller must keep its conservative subset bounds.
    pub fn observe(&mut self, count: u64, fence: &Fence<'_>) -> Result<bool> {
        if self.block.len() as u64 != count {
            return Ok(false);
        }
        self.block.sort_unstable();
        self.block.dedup();
        if self.block.len() < 2 || self.classes.contains(&self.block) {
            return Ok(true);
        }

        // Every new intersection uses this block and either an old class or
        // no other block. Empty and singleton intersections cannot grow again.
        let mut added = BTreeSet::from([self.block.clone()]);
        let mut members = self.members + self.block.len();
        let mut common = Vec::with_capacity(self.block.len());
        for (index, previous) in self.classes.iter().enumerate() {
            if index.is_multiple_of(1024) {
                fence.poll()?;
            }
            if previous[0] > self.block[self.block.len() - 1] {
                break;
            }
            let disjoint = previous[previous.len() - 1] < self.block[0];
            self.work += if disjoint {
                1
            } else {
                previous.len() + self.block.len()
            };
            if self.work > MAX_COMPARISON_WORK {
                return Ok(false);
            }
            if disjoint {
                continue;
            }
            common.clear();
            let mut candidates = self.block.iter().peekable();
            for value in previous {
                while candidates
                    .peek()
                    .is_some_and(|&candidate| candidate < value)
                {
                    candidates.next();
                }
                match candidates.peek() {
                    Some(&candidate) if candidate == value => common.push(*value),
                    None => break,
                    _ => (),
                }
            }
            if common.len() >= 2 && !self.classes.contains(&common) && added.insert(common.clone())
            {
                members += common.len();
            }
            if !self.fits(&added, members) {
                return Ok(false);
            }
        }
        if !self.fits(&added, members) {
            return Ok(false);
        }
        self.classes.extend(added);
        self.members = members;
        Ok(true)
    }

    fn fits(&self, added: &BTreeSet<Vec<u32>>, members: usize) -> bool {
        members <= MAX_STORED_MEMBERS && self.classes.len() + added.len() <= MAX_CLASSES
    }

    pub fn bounds(&self) -> (u64, u64) {
        (self.classes.len() as u64, self.members as u64)
    }
}
