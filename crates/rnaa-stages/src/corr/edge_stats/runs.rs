//! Sort nonnegative finite p-values by IEEE bits, retaining ties and multiplicity.
use anyhow::Result;
use rnaa_runtime::{
    metrics::{Counted, Counter},
    visit_sorted_words,
};
use rnaa_storage::Fence;
use std::{
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::Path,
};

pub(super) const RUN_PAIRS: usize = 1 << 20;
const FAN_IN: usize = 32;
const IO_BYTES: usize = 64 * 1024;
pub(super) const MERGE_BYTES: u128 = ((FAN_IN + 2) * IO_BYTES) as u128;

struct Run {
    path: tempfile::TempPath,
    len: u64,
}

pub(super) struct SortedPairs<'a> {
    directory: &'a Path,
    buffer: Vec<u64>,
    run_pairs: usize,
    runs: Vec<Run>,
}

impl<'a> SortedPairs<'a> {
    pub fn new(directory: &'a Path, pairs: u64) -> Self {
        Self::with_run_pairs(directory, pairs.min(RUN_PAIRS as u64) as usize)
    }

    pub(super) fn with_run_pairs(directory: &'a Path, run_pairs: usize) -> Self {
        Self {
            directory,
            buffer: Vec::with_capacity(run_pairs),
            run_pairs,
            runs: Vec::new(),
        }
    }

    pub fn push(&mut self, key: u64, fence: &Fence<'_>) -> Result<()> {
        if self.buffer.len() == self.run_pairs {
            self.spill(fence)?;
        }
        self.buffer.push(key);
        Ok(())
    }

    fn spill(&mut self, fence: &Fence<'_>) -> Result<()> {
        fence.poll()?;
        self.buffer.sort_unstable();
        let mut file = tempfile::NamedTempFile::new_in(self.directory)?;
        let mut output = BufWriter::with_capacity(
            IO_BYTES,
            Counted::new(file.as_file_mut(), Counter::TempBytesWritten),
        );
        for &key in self.buffer.iter().rev() {
            fence.check()?;
            output.write_all(&key.to_le_bytes())?;
        }
        output.flush()?;
        drop(output);
        self.runs.push(Run {
            path: file.into_temp_path(),
            len: self.buffer.len() as u64,
        });
        self.buffer.clear();
        Ok(())
    }

    pub fn visit_descending(
        mut self,
        fence: &Fence<'_>,
        mut visit: impl FnMut(u64) -> Result<()>,
    ) -> Result<()> {
        fence.poll()?;
        if self.runs.is_empty() {
            self.buffer.sort_unstable();
            for &key in self.buffer.iter().rev() {
                fence.check()?;
                visit(key)?;
            }
            return fence.poll();
        }
        if !self.buffer.is_empty() {
            self.spill(fence)?;
        }
        drop(self.buffer);
        let mut runs = self.runs;
        while runs.len() > FAN_IN {
            let mut merged = Vec::new();
            let mut inputs = runs.into_iter();
            loop {
                let group: Vec<_> = inputs.by_ref().take(FAN_IN).collect();
                match group.len() {
                    0 => break,
                    1 => merged.extend(group),
                    _ => merged.push(merge(self.directory, &group, fence)?),
                }
            }
            runs = merged;
        }
        visit_runs(&runs, fence, visit)
    }
}

fn merge(directory: &Path, group: &[Run], fence: &Fence<'_>) -> Result<Run> {
    let mut file = tempfile::NamedTempFile::new_in(directory)?;
    let mut output = BufWriter::with_capacity(
        IO_BYTES,
        Counted::new(file.as_file_mut(), Counter::TempBytesWritten),
    );
    visit_runs(group, fence, |key| {
        output.write_all(&key.to_le_bytes())?;
        Ok(())
    })?;
    output.flush()?;
    drop(output);
    Ok(Run {
        path: file.into_temp_path(),
        len: group.iter().map(|run| run.len).sum(),
    })
}

fn visit_runs(runs: &[Run], fence: &Fence<'_>, visit: impl FnMut(u64) -> Result<()>) -> Result<()> {
    fence.poll()?;
    let readers = runs
        .iter()
        .map(|run| {
            Ok((
                BufReader::with_capacity(IO_BYTES, File::open(&run.path)?),
                run.len,
            ))
        })
        .collect::<Result<_>>()?;
    visit_sorted_words(readers, std::convert::identity, fence, visit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::{Condition, condition};
    use std::{
        sync::atomic::{AtomicUsize, Ordering},
        time::Duration,
    };

    #[test]
    fn cancelled_merge_removes_its_sorted_runs() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let mut sorted = SortedPairs::with_run_pairs(directory.path(), 2);
        for key in 0..100 {
            sorted.push(key, &Fence::never())?;
        }
        let visited = AtomicUsize::new(0);
        let probe = || {
            if visited.load(Ordering::Relaxed) < 5 {
                Ok(())
            } else {
                Err(Condition::Cancelled.into())
            }
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let error = sorted
            .visit_descending(&fence, |_| {
                visited.fetch_add(1, Ordering::Relaxed);
                Ok(())
            })
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(visited.load(Ordering::Relaxed) < 100);
        assert_eq!(std::fs::read_dir(directory.path())?.count(), 0);
        Ok(())
    }
}
