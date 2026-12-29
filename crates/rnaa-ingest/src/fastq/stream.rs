//! Validate and normalize FASTQ lanes while the engine consumes buffered records.
mod budget;
use super::{FastqInputs, FastqLimits, FastqSummary, PackedBatch, layout::Lane, reader};
use anyhow::{Context, Result, anyhow};
pub(crate) use budget::{DecodeBudget, GrowthRefused, ScratchRelease, ShapeAdmission};
use budget::{grow_shape, packed_growth_fits};
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_storage::{
    Fence,
    error::{Condition, tag},
    manifest::VerifiedArtifactReader,
};
use std::{
    io::{self, BufRead, Read, Take},
    path::Path,
    slice,
};

const BUFFER_BYTES: usize = 64 * 1024;
const RETAINED_METADATA_BYTES: usize = 8 * 1024;

pub(crate) const MAX_FRAGMENTS: u64 = u32::MAX as u64;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct StreamingBounds {
    pub(crate) min_mate_sequence_bytes: [usize; 2],
    pub(crate) max_mate_sequence_bytes: [usize; 2],
    pub(crate) max_fragments: u64,
    pub(crate) decoded_bytes: [Option<u64>; 2],
    pub(crate) max_mate_record_bytes: [u64; 2],
    pub(crate) max_mate_packed_bytes: [u64; 2],
    pub(crate) max_mate_packed_growth_bytes: [Option<u64>; 2],
}

impl StreamingBounds {
    #[cfg(test)]
    pub(crate) fn from_observed(summary: &FastqSummary) -> Self {
        Self {
            min_mate_sequence_bytes: summary
                .min_mate_sequence_bytes
                .map(|length| length.max(summary.min_sequence_bytes)),
            max_mate_sequence_bytes: [0, 1].map(|mate| summary.max_mate_length(mate)),
            max_fragments: summary.fragments,
            decoded_bytes: [None; 2],
            max_mate_record_bytes: [0, 1].map(|mate| summary.max_mate_record(mate)),
            max_mate_packed_bytes: summary.max_mate_packed_bytes,
            max_mate_packed_growth_bytes: summary.mate_packed_growth_bytes,
        }
    }

    /// Accept any records, for reads that are not handed to the mapper in bulk.
    pub(crate) fn unlimited(paired: bool) -> Self {
        Self {
            min_mate_sequence_bytes: [1; 2],
            max_mate_sequence_bytes: [usize::MAX; 2],
            ..Self::typical(paired, u64::MAX)
        }
    }

    pub(crate) fn typical(paired: bool, max_fragments: u64) -> Self {
        // Paired sampling groups multiple parser batches in an 8 MiB job.
        // Single-end jobs hold one fixed record batch and cover 300-cycle reads.
        let (min_sequence_bytes, max_sequence_bytes) = if paired { (64, 256) } else { (1, 384) };
        Self {
            min_mate_sequence_bytes: [min_sequence_bytes; 2],
            max_mate_sequence_bytes: [max_sequence_bytes; 2],
            max_fragments,
            decoded_bytes: [None; 2],
            max_mate_record_bytes: [u64::MAX; 2],
            max_mate_packed_bytes: [u64::MAX; 2],
            max_mate_packed_growth_bytes: [None; 2],
        }
    }

    pub(crate) fn covers(
        self,
        mate: usize,
        seen: &FastqSummary,
        record_bytes: u64,
        packed_sequence_bytes: u64,
    ) -> bool {
        seen.fragments <= self.max_fragments
            && record_bytes <= self.max_mate_record_bytes[mate]
            && packed_sequence_bytes <= self.max_mate_packed_bytes[mate]
            && packed_growth_fits(
                self.max_mate_packed_growth_bytes[mate],
                seen.mate_packed_growth_bytes[mate],
            )
            && seen.min_sequence_bytes >= self.min_mate_sequence_bytes[mate]
            && seen.max_sequence_bytes <= self.max_mate_sequence_bytes[mate]
            && self.decoded_bytes[mate].is_none_or(|bytes| seen.decoded_bytes <= bytes)
    }
}

pub(crate) struct MateObservation {
    /// The record bound describes live scratch. The sequence and packed
    /// bounds still describe the whole prefix passed to the mapper.
    pub(crate) summary: FastqSummary,
    pub(crate) finished: bool,
}

impl CheckedFastq<'_> {
    #[cfg(test)]
    pub(crate) fn outside_envelope(&self) -> bool {
        self.failure
            .as_ref()
            .is_some_and(|error| error.is::<GrowthRefused>())
    }

    #[cfg(test)]
    pub(crate) fn take_input_error(&mut self) -> Option<anyhow::Error> {
        if self.outside_envelope() {
            None
        } else {
            self.failure.take()
        }
    }

    /// Preserve the reader's typed error across engine calls that report I/O errors.
    pub(crate) fn finish_engine<T>(
        mut self,
        mut second: Option<Self>,
        engine: Result<T>,
    ) -> Result<Option<(T, FastqSummary)>> {
        let mut retry = false;
        for reader in std::iter::once(&mut self).chain(second.as_mut()) {
            if let Some(error) = reader.failure.take() {
                if !error.is::<GrowthRefused>() {
                    return Err(error);
                }
                retry = true;
            }
        }
        if retry {
            return Ok(None);
        }
        Ok(Some((engine?, self.finish(second)?)))
    }

    pub(super) fn finish(self, second: Option<Self>) -> Result<FastqSummary> {
        let (mut summary, lanes) = self.finish_mate()?;
        if let Some(second) = second {
            let (second, other_lanes) = second.finish_mate()?;
            if lanes != other_lanes {
                return Err(tag(
                    anyhow!("paired FASTQ lane counts or ordered read identifiers differ"),
                    Condition::InvalidInput,
                ));
            }
            summary.add_decoded_bytes(second.decoded_bytes)?;
            summary.max_line_bytes = summary.max_line_bytes.max(second.max_line_bytes);
            summary.max_record_bytes = summary.max_record_bytes.max(second.max_record_bytes);
            summary.min_record_bytes = summary.min_record_bytes.min(second.min_record_bytes);
            summary.max_sequence_bytes = summary.max_sequence_bytes.max(second.max_sequence_bytes);
            summary.min_sequence_bytes = summary.min_sequence_bytes.min(second.min_sequence_bytes);
            summary.min_mate_sequence_bytes[1] = second.min_mate_sequence_bytes[1];
            summary.max_mate_sequence_bytes[1] = second.max_mate_sequence_bytes[1];
            summary.max_mate_record_bytes[1] = second.max_mate_record_bytes[1];
            summary.max_mate_packed_bytes[1] = second.max_mate_packed_bytes[1];
            summary.mate_packed_growth_bytes[1] = second.mate_packed_growth_bytes[1];
            summary.r2_normalized_bytes = second.r2_normalized_bytes;
        }
        summary.read_records = summary.fragments * if summary.paired { 2 } else { 1 };
        Ok(summary)
    }
}

type LaneInput<'a> = (&'a Path, Take<reader::Decoded<VerifiedArtifactReader<'a>>>);

pub(crate) struct CheckedFastq<'a> {
    sources: &'a FastqInputs,
    lanes: slice::Iter<'a, Lane>,
    mate: usize,
    input: Option<LaneInput<'a>>,
    lane_bytes: u64,
    limits: FastqLimits,
    fence: &'a Fence<'a>,
    progress: MateProgress<'a>,
    finished_lanes: usize,
    record: reader::Record,
    output: Vec<u8>,
    consumed: usize,
    borrowed: usize,
    scratch_released: bool,
    parallel_gzip: bool,
    failure: Option<anyhow::Error>,
}
struct MateProgress<'a> {
    mate: usize,
    bounds: StreamingBounds,
    budget: &'a DecodeBudget<'a>,
    admit_shape: Option<&'a ShapeAdmission<'a>>,
    batch_records: u64,
    packed: PackedBatch,
    observed: FastqSummary,
    max_scratch_bytes: u64,
    lane_records: u64,
    read_ids: Sha256,
    prefix: Option<ReplayPrefix>,
}

struct ReplayPrefix {
    original_remaining: u64,
    buffered_bytes: usize,
}

impl<'a> CheckedFastq<'a> {
    pub(crate) fn new(
        sources: &'a FastqInputs,
        mate: usize,
        bounds: StreamingBounds,
        budget: &'a DecodeBudget<'a>,
        fence: &'a Fence<'a>,
    ) -> Self {
        let limits = FastqLimits {
            max_decoded_bytes: bounds.decoded_bytes[mate].or(sources.limits.max_decoded_bytes),
            ..sources.limits
        };
        let lanes = &sources.layout.lanes;
        Self {
            sources,
            lanes: lanes.iter(),
            mate,
            input: None,
            lane_bytes: sources.decoded_lane_bytes_upper(mate),
            limits,
            fence,
            progress: MateProgress {
                mate,
                bounds,
                budget,
                admit_shape: None,
                batch_records: 0,
                packed: PackedBatch::default(),
                observed: FastqSummary {
                    paired: sources.paired(),
                    lanes: lanes.len(),
                    min_record_bytes: u64::MAX,
                    ..Default::default()
                },
                max_scratch_bytes: 0,
                lane_records: 0,
                read_ids: Sha256::new(),
                prefix: None,
            },
            finished_lanes: 0,
            record: reader::Record::default(),
            output: Vec::with_capacity(BUFFER_BYTES),
            consumed: 0,
            borrowed: 0,
            scratch_released: false,
            parallel_gzip: false,
            failure: None,
        }
    }

    pub(crate) fn with_shape_admission(
        mut self,
        batch_records: u64,
        admit: Option<&'a ShapeAdmission<'a>>,
    ) -> Self {
        self.progress.admit_shape = admit;
        self.progress.batch_records = batch_records;
        self
    }

    /// Decode size-tagged gzip members on threads the caller has admitted.
    pub(crate) fn parallel_gzip(mut self, enabled: bool) -> Self {
        self.parallel_gzip = enabled;
        self
    }

    pub(crate) fn elide_metadata(mut self, enabled: bool) -> Self {
        self.record.elide_metadata = enabled;
        self
    }

    /// Collect complete records from the original normalized byte window.
    /// The next record stays buffered for the mapper, even after compaction.
    pub(crate) fn replay_prefix(&mut self, original_bytes: u64) -> Result<Vec<u8>> {
        self.progress.prefix = Some(ReplayPrefix {
            original_remaining: original_bytes,
            buffered_bytes: 0,
        });
        let mut replay = Vec::new();
        while !self.fill_buf()?.is_empty() {
            let prefix = self.progress.prefix.as_ref().expect("active replay prefix");
            let bytes = prefix.buffered_bytes;
            let done = prefix.original_remaining == 0;
            replay.extend_from_slice(&self.fill_buf()?[..bytes]);
            self.consume(bytes);
            if done {
                break;
            }
        }
        self.progress.prefix = None;
        Ok(replay)
    }

    fn refill(&mut self) -> Result<()> {
        if let Some(prefix) = &mut self.progress.prefix {
            prefix.buffered_bytes = 0;
        }
        if std::mem::take(&mut self.scratch_released) {
            let sequence = self.progress.observed.max_sequence_bytes;
            if let Some(bounds) = self
                .progress
                .budget
                .reclaim_record_buffer(self.mate, sequence)?
            {
                self.progress.bounds = bounds;
            }
        }
        let mut refill = self.progress.budget.paired.as_ref().map(|paired| {
            let (bounds, guard) = paired.begin_refill(self.mate);
            self.progress.bounds = bounds;
            guard
        });
        self.read_refill()?;
        if let Some(refill) = &mut refill {
            let mut summary = self.progress.observed.clone();
            // The fixed allowance covers short refills. A large refill
            // holds the last record and at most one fixed-size prefix.
            summary.max_mate_record_bytes[self.mate] = self.progress.max_scratch_bytes;
            summary.max_record_bytes = if self.output.capacity() > 2 * BUFFER_BYTES {
                self.record.scratch_bytes
            } else {
                0
            };
            refill.observed = Some(MateObservation {
                summary,
                finished: self.finished_lanes == self.progress.observed.lanes,
            });
        }
        Ok(())
    }

    fn read_refill(&mut self) -> Result<()> {
        self.output.clear();
        self.consumed = 0;
        self.fence.poll()?;
        while self.output.len() < BUFFER_BYTES {
            if self.input.is_none() {
                let Some(lane) = self.lanes.next() else { break };
                let index = if self.mate == 0 {
                    lane.first
                } else {
                    lane.second.context("FASTQ lane has no second mate")?
                };
                let (path, input) = self.sources.open(index, self.parallel_gzip, self.fence)?;
                self.input = Some((path, input.take(self.lane_bytes)));
            }
            let (path, input) = self.input.as_mut().expect("open lane");
            if input.limit() == 0 && !input.get_mut().fill_buf()?.is_empty() {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "FASTQ source exceeds its captured size bound: {}",
                    path.display()
                )));
            }
            let progress = &mut self.progress;
            {
                let bytes = input.fill_buf()?;
                let accepted = progress
                    .validate_plain_prefix(bytes, self.limits)
                    .with_context(|| format!("reading FASTQ {}", path.display()))?;
                if accepted != 0 {
                    if self.output.is_empty() {
                        self.borrowed = accepted;
                    } else {
                        self.output.extend_from_slice(&bytes[..accepted]);
                        input.consume(accepted);
                    }
                    break;
                }
            }
            if !progress
                .read_record(&mut self.record, input, self.limits, self.fence)
                .with_context(|| format!("reading FASTQ {}", path.display()))?
            {
                if progress.lane_records == 0 {
                    return Err(tag(
                        anyhow!("FASTQ lane {} contains no reads", path.display()),
                        Condition::InvalidInput,
                    ));
                }
                let (_, input) = self.input.take().expect("exhausted lane");
                input.into_inner().into_inner().finish()?;
                self.finished_lanes += 1;
                progress.lane_records = 0;
                // Each ID ends with a newline. A blank record marks the lane boundary.
                progress.read_ids.update(b"\n");
                continue;
            }
            let bytes = self.record.lines.iter().map(Vec::len).sum();
            progress.accept_record(
                (self.record.wire_bytes, self.record.scratch_bytes),
                self.record.normalized_bytes,
                bytes,
                self.record.sequence_bytes,
            )?;
            if bytes >= BUFFER_BYTES - self.output.len() {
                // Complete this refill with one allocation for the full record.
                self.output.reserve_exact(bytes);
            }
            for line in &self.record.lines {
                self.output.extend_from_slice(line);
            }
            // Descriptions and separators can peak on different records.
            // Keep only small allocations for their next use.
            for line in [0, 2] {
                if self.record.lines[line].capacity() > RETAINED_METADATA_BYTES {
                    self.record.lines[line] = Vec::new();
                }
            }
        }
        Ok(())
    }

    fn finish_mate(self) -> Result<(FastqSummary, [u8; 32])> {
        self.fence.poll()?;
        let progress = self.progress;
        if self.input.is_some()
            || self.finished_lanes != progress.observed.lanes
            || self.consumed != self.output.len()
            || self.borrowed != 0
        {
            return Err(tag(
                anyhow!("engine did not consume the expected FASTQ lanes and records"),
                Condition::InputChanged,
            ));
        }
        let mut observed = progress.observed;
        observed.min_mate_sequence_bytes[self.mate] = observed.min_sequence_bytes;
        observed.max_mate_sequence_bytes[self.mate] = observed.max_sequence_bytes;
        observed.max_mate_record_bytes[self.mate] = observed.max_record_bytes;
        Ok((observed, progress.read_ids.finalize().into()))
    }
}

impl MateProgress<'_> {
    fn read_record(
        &mut self,
        record: &mut reader::Record,
        input: &mut dyn BufRead,
        limits: FastqLimits,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let bounds = &mut self.bounds;
        let admit = self.admit_shape;
        let mate = self.mate;
        let packed_bytes = self.packed.bases;
        let budget = self.budget;
        let max_scratch_bytes = self.max_scratch_bytes;
        let pairing = self.observed.paired.then_some(&mut self.read_ids);
        record.read(
            input,
            limits,
            &mut self.observed,
            fence,
            pairing,
            |bytes, observed| {
                if bytes > bounds.max_mate_record_bytes[mate] {
                    // Only scratch bytes change before the record is complete.
                    let mut partial = observed.clone();
                    partial.max_mate_record_bytes[mate] = max_scratch_bytes;
                    partial.max_record_bytes = bytes;
                    if partial.fragments == 0 {
                        partial.min_sequence_bytes = bounds.min_mate_sequence_bytes[mate];
                    }
                    grow_shape(bounds, admit, mate, &partial, packed_bytes, budget)?;
                }
                budget.reserve_record_buffer(mate, bytes)
            },
        )
    }

    fn validate_plain_prefix(&mut self, bytes: &[u8], limits: FastqLimits) -> Result<usize> {
        let mut accepted = 0;
        while let Some(record) = reader::PlainRecord::get(&bytes[accepted..]) {
            record.observe(limits, &mut self.observed)?;
            if self.observed.paired {
                reader::hash_read_id(&mut self.read_ids, record.lines[0]);
            }
            let wire = record.bytes as u64;
            self.accept_record((wire, wire), wire, record.bytes, record.lines[1].len() - 1)?;
            accepted += record.bytes;
        }
        Ok(accepted)
    }

    fn accept_record(
        &mut self,
        (wire, scratch): (u64, u64),
        normalized: u64,
        emitted: usize,
        sequence_bytes: usize,
    ) -> Result<()> {
        if self.batch_records != 0 {
            // Mapper batches continue across lane boundaries and start at the
            // first record, including any replayed orientation prefix.
            self.observed.note_packed(
                self.mate,
                sequence_bytes,
                self.batch_records,
                &mut self.packed,
            )?;
        }
        self.observed.fragments += 1;
        self.observed.note_normalized(self.mate, normalized)?;
        if let Some(prefix) = &mut self.prefix {
            match prefix.original_remaining.checked_sub(normalized) {
                Some(remaining) => {
                    prefix.original_remaining = remaining;
                    prefix.buffered_bytes += emitted;
                }
                None => prefix.original_remaining = 0,
            }
        }
        self.max_scratch_bytes = self.max_scratch_bytes.max(scratch);
        self.check_bounds(scratch)?;
        self.budget
            .count(self.mate, wire, normalized, &self.observed)?;
        self.lane_records += 1;
        Ok(())
    }

    fn check_bounds(&mut self, record_bytes: u64) -> Result<()> {
        let seen = &self.observed;
        if !self
            .bounds
            .covers(self.mate, seen, record_bytes, self.packed.bases)
        {
            if let Some(limit) = self.bounds.decoded_bytes[self.mate]
                && seen.decoded_bytes > limit
            {
                return Err(super::decoded_limit_exceeded(limit));
            }
            let mut needed = seen.clone();
            needed.max_mate_record_bytes[self.mate] = self.max_scratch_bytes;
            needed.max_record_bytes = record_bytes;
            grow_shape(
                &mut self.bounds,
                self.admit_shape,
                self.mate,
                &needed,
                self.packed.bases,
                self.budget,
            )?;
        }
        Ok(())
    }
}

impl BufRead for CheckedFastq<'_> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if let Some(error) = &self.failure {
            return Err(io::Error::other(format!("{error:#}")));
        }
        let checked = self.fence.check().and_then(|()| {
            if self.borrowed == 0 && self.consumed == self.output.len() {
                self.refill()?;
            }
            Ok(())
        });
        if let Err(error) = checked {
            let message = format!("{error:#}");
            self.failure = Some(error);
            return Err(io::Error::other(message));
        }
        if self.borrowed != 0 {
            let (_, input) = self.input.as_mut().expect("borrowed from open lane");
            let bytes = input.fill_buf()?;
            return Ok(&bytes[..self.borrowed]);
        }
        Ok(&self.output[self.consumed..])
    }

    fn consume(&mut self, n: usize) {
        if self.borrowed != 0 {
            let count = n.min(self.borrowed);
            self.input
                .as_mut()
                .expect("borrowed from open lane")
                .1
                .consume(count);
            self.borrowed -= count;
        } else {
            self.consumed += n.min(self.output.len() - self.consumed);
            if self.consumed == self.output.len() && self.output.capacity() > 2 * BUFFER_BYTES {
                self.output = Vec::with_capacity(BUFFER_BYTES);
                self.consumed = 0;
                self.scratch_released = self.progress.budget.release.is_some();
                self.progress.budget.release_record_buffer(self.mate);
            }
        }
    }
}
impl Read for CheckedFastq<'_> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        let mut bytes = self.fill_buf()?;
        let count = bytes.read(output)?;
        self.consume(count);
        Ok(count)
    }
}
#[cfg(test)]
mod tests;
