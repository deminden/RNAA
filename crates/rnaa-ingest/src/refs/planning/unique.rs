//! Exact clean-kmer cardinality using bounded sorting and external merge runs.
//! Only the cardinality escapes; neither a graph nor an all-kmer set is retained.
use super::SourceCopy;
use anyhow::{Context, Result};
use rnaa_runtime::visit_sorted_words;
use rnaa_storage::Fence;
use rnaa_storage::resources::{
    DiskRequest, ExecutionResources, ResourceAdmissionError, ResourceRequest, ResourceReservation,
};
use std::{
    cmp::Reverse,
    fs::{self, File},
    io::{BufReader, BufWriter, Write},
    path::PathBuf,
};

// Use 16 MiB of the planner's 64 MiB base allowance to reduce merge runs.
const WORDS: usize = 1 << 21;
const FAN_IN: usize = 32;
const WINDOW: u64 = 16 * 1024 * 1024;
const METADATA: u64 = 4 * 1024 * 1024;
#[cfg(test)]
mod tests;
#[derive(Clone, Copy)]
struct Run {
    id: u64,
    words: u64,
}
pub(super) struct UniqueWords<'a> {
    directory: tempfile::TempDir,
    words: Vec<u64>,
    levels: Vec<Vec<Run>>,
    sequence: u64,
    writes: u64,
    promised_until: u64,
    source_copy: Option<SourceCopy<'a>>,
    fence: &'a Fence<'a>,
    // Last field: scratch files and all buffers end before their owner releases.
    guard: ResourceReservation,
}
impl<'a> UniqueWords<'a> {
    pub fn new(
        context: &ExecutionResources,
        memory: u64,
        workspace: &std::path::Path,
        source_copy: Option<SourceCopy<'a>>,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        let disks = std::iter::once(DiskRequest::new(workspace, WINDOW + METADATA))
            .chain(source_copy.and_then(SourceCopy::disk_remaining))
            .collect();
        let guard = context.reserve("fasta_plan", ResourceRequest::new(1, memory, disks), fence)?;
        tracing::debug!(stage=%guard.snapshot().owner.stage, "admitted reference k-mer planning");
        Ok(Self {
            directory: tempfile::Builder::new()
                .prefix("rnaa-reference-plan-")
                .tempdir_in(workspace)?,
            words: Vec::with_capacity(WORDS),
            levels: Vec::new(),
            sequence: 0,
            writes: 0,
            promised_until: WINDOW,
            source_copy,
            fence,
            guard,
        })
    }
    fn path(&self, run: Run) -> PathBuf {
        self.directory.path().join(format!("{}.keys", run.id))
    }
    fn new_run(&mut self) -> Result<Run> {
        let id = self.sequence;
        self.sequence = self
            .sequence
            .checked_add(1)
            .context("reference planning run counter overflows")?;
        Ok(Run { id, words: 0 })
    }
    fn write(&mut self, output: &mut BufWriter<File>, bytes: &[u8]) -> Result<()> {
        let next = self
            .writes
            .checked_add(bytes.len() as u64)
            .context("reference planning writes overflow")?;
        if next > self.promised_until {
            self.fence.poll()?;
            output.flush()?;
            let mut claim = self.guard.snapshot().requested.clone();
            // Keep the scratch allowance and refresh the bytes left to copy.
            claim.disks.truncate(1);
            claim
                .disks
                .extend(self.source_copy.and_then(SourceCopy::disk_remaining));
            if self
                .guard
                .try_resize(claim)
                .map_err(ResourceAdmissionError::new)?
                .is_some()
            {
                return Err(ResourceAdmissionError::new(anyhow::anyhow!(
                    "reference planner scratch cannot grow within shared disk capacity"
                ))
                .into());
            }
            self.promised_until = self
                .writes
                .checked_add(WINDOW)
                .context("reference planning window overflows")?;
        }
        output.write_all(bytes)?;
        self.writes = next;
        Ok(())
    }
    pub fn push(&mut self, word: u64) -> Result<()> {
        self.words.push(word);
        if self.words.len() == WORDS {
            self.flush()?;
        }
        Ok(())
    }
    fn flush(&mut self) -> Result<()> {
        if self.words.is_empty() {
            return Ok(());
        }
        self.fence.poll()?;
        let mut words = std::mem::take(&mut self.words);
        words.sort_unstable();
        words.dedup();
        self.fence.poll()?;
        let mut run = self.new_run()?;
        let mut output = BufWriter::with_capacity(65536, File::create(self.path(run))?);
        let mut bytes = [0_u8; 65536];
        for chunk in words.chunks(bytes.len() / 8) {
            self.fence.poll()?;
            for (word, slot) in chunk.iter().zip(bytes.as_chunks_mut::<8>().0) {
                slot.copy_from_slice(&word.to_le_bytes());
            }
            self.write(&mut output, &bytes[..chunk.len() * 8])?;
        }
        output.flush()?;
        if run.id == 0 {
            tracing::debug!(words = words.len(), "wrote first reference k-mer run");
        }
        run.words = words.len() as u64;
        words.clear();
        self.words = words;
        self.add(0, run)
    }
    fn add(&mut self, level: usize, run: Run) -> Result<()> {
        if level >= self.levels.len() {
            self.levels.push(Vec::new());
        }
        self.levels[level].push(run);
        if self.levels[level].len() == FAN_IN {
            let inputs = std::mem::take(&mut self.levels[level]);
            let merged = self.merge(&inputs)?;
            self.add(level + 1, merged)?;
        }
        Ok(())
    }
    fn readers(&self, runs: &[Run]) -> Result<Vec<(BufReader<File>, u64)>> {
        self.fence.poll()?;
        runs.iter()
            .map(|&run| Ok((BufReader::new(File::open(self.path(run))?), run.words)))
            .collect()
    }
    fn merge(&mut self, runs: &[Run]) -> Result<Run> {
        let readers = self.readers(runs)?;
        let mut output_run = self.new_run()?;
        let mut output = BufWriter::with_capacity(65536, File::create(self.path(output_run))?);
        visit_unique(readers, self.fence, |word| {
            self.write(&mut output, &word.to_le_bytes())?;
            output_run.words += 1;
            Ok(())
        })?;
        output.flush()?;
        drop(output);
        self.fence.check_now()?;
        for &run in runs {
            fs::remove_file(self.path(run))?;
        }
        Ok(output_run)
    }
    pub fn finish(mut self) -> Result<u64> {
        self.flush()?;
        let mut runs = self.levels.iter().flatten().copied().collect::<Vec<_>>();
        while runs.len() > FAN_IN {
            let mut next = Vec::new();
            for inputs in runs.chunks(FAN_IN) {
                next.push(if inputs.len() == 1 {
                    inputs[0]
                } else {
                    self.merge(inputs)?
                });
            }
            runs = next;
        }
        let mut count = 0;
        visit_unique(self.readers(&runs)?, self.fence, |_| {
            count += 1;
            Ok(())
        })?;
        Ok(count)
    }
}

fn visit_unique(
    runs: Vec<(BufReader<File>, u64)>,
    fence: &Fence<'_>,
    mut visit: impl FnMut(u64) -> Result<()>,
) -> Result<()> {
    let mut last = None;
    visit_sorted_words(runs, Reverse, fence, |word| {
        if last != Some(word) {
            visit(word)?;
            last = Some(word);
        }
        Ok(())
    })
}
