//! Memory and disk estimates of a streamed run, and capped metadata writes.
use super::native::engine::{
    BATCH_BYTES, BLOCK_BYTES, BLOCKS_PER_MATE, SAMPLE_BASES, SAMPLE_READS, Settings,
};
use crate::fastq::{FastqInputs, FastqSummary, MemberWriter, grow_bound};
use anyhow::{Context, Result};
use rnaa_storage::{
    Fence, ManifestArtifact,
    error::{Condition, condition},
    resources::{ResourceAdmissionError, ResourceRequest},
};
use std::path::Path;
const MIB: u64 = 1024 * 1024;
const GZIP_EXPANSION_DENOMINATOR: u128 = 4;
const MIN_NORMALIZED_RECORD_BYTES: u64 = 8;
pub(super) const COMPRESSED_OUTPUT_BUFFER_BYTES: usize = 64 * 1024;

/// What the engine holds besides data that grows with its input: decoders,
/// fixed tables, summary statistics and allocator slack.
const ENGINE_BYTES: u64 = 40 * MIB;
/// A batch is held as input text with record offsets, as trimmed columns per
/// chunk and joined, and as text again. fasterp keeps spare buffers.
const BATCH_COPIES: u64 = 10;
/// Per-cycle counters of one statistics block, including vector growth.
const CYCLE_BYTES: u64 = 2 * 128;
/// Per-cycle curves while fasterp builds its report, before and after trimming.
/// Measured at 1440 bytes with reads of a million bases.
const REPORT_CYCLE_BYTES: u64 = 1600;
/// The duplicate filter sets two bits of a 1 GiB table per fragment.
const DUPLICATE_FILTER_BYTES: u64 = 1024 * MIB;
const DUPLICATE_PAGES_BYTES: u64 = 2 * 16 * 1024;

/// The input seen or admitted so far, as far as memory depends on it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Shape {
    /// Normalized text of both mates.
    pub volume: u64,
    /// Text held for adapter detection in single-end reads.
    pub sample: u64,
    pub fragments: u64,
    pub record: [u64; 2],
    pub sequence: [u64; 2],
}

impl Shape {
    fn zip(self, other: Self, combine: impl Fn(u64, u64) -> u64) -> Self {
        let both = |a: [u64; 2], b: [u64; 2]| std::array::from_fn(|mate| combine(a[mate], b[mate]));
        Self {
            volume: combine(self.volume, other.volume),
            sample: combine(self.sample, other.sample),
            fragments: combine(self.fragments, other.fragments),
            record: both(self.record, other.record),
            sequence: both(self.sequence, other.sequence),
        }
    }

    pub fn max(self, other: Self) -> Self {
        self.zip(other, u64::max)
    }

    pub fn min(self, other: Self) -> Self {
        self.zip(other, u64::min)
    }

    pub fn covers(self, other: Self) -> bool {
        self.max(other) == self
    }

    /// Double each bound that `needed` exceeds.
    pub fn grown(self, needed: Self, limit: Self) -> Self {
        let grown = self.zip(needed, |current, needed| {
            grow_bound(current, needed, u64::MAX)
        });
        grown.min(limit).max(needed)
    }

    /// Note a record that a decoding thread is about to hand over.
    pub fn observe(&mut self, mate: usize, volume: u64, record: u64, seen: Option<&FastqSummary>) {
        self.record[mate] = self.record[mate].max(record);
        let Some(seen) = seen else { return };
        self.volume = self.volume.max(volume);
        self.fragments = self.fragments.max(seen.fragments);
        self.sequence[mate] = self.sequence[mate].max(seen.max_sequence_bytes as u64);
        if !seen.paired
            && seen.fragments <= SAMPLE_READS
            && seen.total_sequence_bytes <= SAMPLE_BASES
        {
            self.sample = self.volume;
        }
    }
}

#[derive(Debug, serde::Serialize)]
pub(super) struct Estimate {
    pub memory_bytes: u64,
    pub staging_bytes: u64,
    pub read_output_bytes: u64,
    pub metadata_bytes: u64,
    pub native_threads: usize,
    pub model: &'static str,
}
impl Estimate {
    pub fn new(
        shape: Shape,
        paired: bool,
        witness_json_bytes: u64,
        settings: Settings,
    ) -> Result<Self> {
        let mates = if paired { 2 } else { 1 };
        let Shape {
            volume,
            sample,
            fragments,
            record,
            sequence,
        } = shape;
        let sum = |values: [u64; 2]| {
            values[..mates]
                .iter()
                .copied()
                .map(u128::from)
                .sum::<u128>()
        };
        let (records, cycles) = (sum(record), sum(sequence));
        let mates = mates as u128;
        // A batch passes its target by at most one record of each mate.
        let batch = (BATCH_BYTES as u128 + records + 2).min(u128::from(volume));
        // Each chunk of a batch counts cycles up to its longest read. The
        // chunks together hold no more cycles than the batch has bases.
        let chunks = 4 * settings.threads as u128;
        let counters = u128::from(CYCLE_BYTES) * ((chunks * cycles).min(batch / 2) + cycles);
        let curves = u128::from(REPORT_CYCLE_BYTES) * cycles;
        let blocks = BLOCKS_PER_MATE as u128 * (mates * BLOCK_BYTES as u128 + records + 2);
        let duplicates = if settings.duplication {
            (u128::from(fragments) * u128::from(DUPLICATE_PAGES_BYTES))
                .min(u128::from(DUPLICATE_FILTER_BYTES))
        } else {
            0
        };
        // Reports have fixed summary fields. Allow for output paths,
        // execution metadata and pretty encoding of the input witnesses.
        let metadata = u128::from(MIB) + u128::from(witness_json_bytes) * 4;
        let outputs = u128::from(MemberWriter::memory_bytes(settings.threads))
            + BLOCK_BYTES as u128
            + COMPRESSED_OUTPUT_BUFFER_BYTES as u128;
        let memory = u128::from(ENGINE_BYTES)
            + u128::from(BATCH_COPIES) * batch
            + u128::from(sample) * 5 / 4
            + counters
            + curves
            + blocks
            + duplicates
            + crate::fastq::normalizer_memory(
                paired,
                record.map(|bytes| bytes + 1),
                sequence.map(|bytes| bytes as usize),
            )
            + mates * outputs
            + (settings.threads as u128 + 2) * 2 * u128::from(MIB)
            + metadata * 4;
        // Reserve for incompressible input and the gzip framing of each mate.
        // Deflate can emit fixed codes and block headers for expanded data.
        let total = u128::from(volume);
        let read_output = total + total.div_ceil(GZIP_EXPANSION_DENOMINATOR) + mates * 64 * 1024;
        Ok(Self {
            memory_bytes: u64::try_from(memory)
                .context("preprocessing memory estimate overflows")?,
            staging_bytes: 0,
            read_output_bytes: u64::try_from(read_output)?,
            metadata_bytes: u64::try_from(metadata)
                .context("preprocessing metadata estimate overflows")?,
            native_threads: settings.threads,
            model: "fasterp-run-streaming-v1",
        })
    }

    /// Bounds that no input of these sources can pass.
    pub fn limit(sources: &FastqInputs) -> Shape {
        let files = sources.inputs().len() as u64;
        let mates = 1 + u64::from(sources.paired());
        // Normalization can append one final newline to each lane.
        let volume = sources.decoded_bytes_upper().saturating_add(files);
        let record = sources
            .mate_record_bytes_upper()
            .map(|bytes| bytes.min(volume));
        Shape {
            volume,
            sample: if sources.paired() { 0 } else { volume },
            fragments: sources
                .fragments_upper()
                .min(volume / (MIN_NORMALIZED_RECORD_BYTES * mates)),
            record,
            sequence: record.map(|bytes| (bytes / 2).min(sources.limits.max_line_bytes as u64)),
        }
    }

    pub fn request(&self, output: &Path, pending_output: u64) -> Result<ResourceRequest> {
        Ok(ResourceRequest::on_disk(
            self.native_threads as u64,
            self.memory_bytes,
            output.into(),
            self.metadata_bytes
                .checked_add(pending_output)
                .context("preprocessing output estimate overflows")?,
        ))
    }
}
pub(super) fn write_metadata(
    kind: &str,
    path: &Path,
    value: &impl serde::Serialize,
    remaining: &mut u64,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    let witness = ManifestArtifact::write_json_checked(kind, path, value, Some(*remaining), fence)
        .map_err(|error| {
            if condition(&error) == Some(Condition::ResourceRefused) {
                ResourceAdmissionError::new(
                    error.context("preprocessing metadata exceeds its reserved byte promise"),
                )
                .into()
            } else {
                error
            }
        })?;
    *remaining -= witness.bytes;
    Ok(witness)
}

#[cfg(test)]
mod tests;
