//! Validate and normalize FASTQ lanes while the engine consumes buffered records.
use super::{FastqInputs, FastqLimits, FastqSummary, PackedBatch, layout::Lane, reader};
use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    Fence,
    error::{Condition, tag},
    manifest::VerifiedArtifactReader,
};
use sha2::{Digest, Sha256};
use std::{
    io::{self, BufRead, Read, Take},
    path::Path,
    slice,
    sync::{
        Condvar, Mutex,
        atomic::{AtomicU64, Ordering},
    },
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

fn packed_growth_fits(limit: Option<u64>, observed: Option<u64>) -> bool {
    limit.is_none_or(|limit| observed.unwrap_or(0) <= limit)
}

pub(crate) struct MateObservation {
    /// The record bound describes live scratch. The sequence and packed
    /// bounds still describe the whole prefix passed to the mapper.
    pub(crate) summary: FastqSummary,
    pub(crate) finished: bool,
}

pub(crate) type ShapeAdmission<'a> = dyn Fn(
        usize,
        &FastqSummary,
        u64,
        Option<&MateObservation>,
        bool,
        &mut StreamingBounds,
    ) -> Result<bool>
    + Sync
    + 'a;
pub(crate) type ScratchRelease<'a> =
    dyn Fn(usize, usize) -> Result<Option<StreamingBounds>> + Sync + 'a;
type RecordAdmission<'a> =
    dyn Fn(usize, u64, u64, [u64; 2], Option<&FastqSummary>) -> Result<()> + Sync + 'a;

#[derive(Debug)]
pub(crate) struct GrowthRefused;

impl std::fmt::Display for GrowthRefused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("streamed FASTQ input needs a larger reservation")
    }
}

impl std::error::Error for GrowthRefused {}

fn grow_shape(
    bounds: &mut StreamingBounds,
    admit: Option<&ShapeAdmission<'_>>,
    mate: usize,
    seen: &FastqSummary,
    packed_bytes: u64,
    budget: &DecodeBudget<'_>,
) -> Result<()> {
    if let Some(admit) = admit
        && let Some(expanded) = match &budget.paired {
            Some(paired) => paired.resize(mate, seen, |other, reclaim_peer, bounds| {
                admit(mate, seen, packed_bytes, other, reclaim_peer, bounds)
            }),
            None => admit(mate, seen, packed_bytes, None, false, bounds)
                .map(|admitted| admitted.then_some(*bounds)),
        }?
    {
        debug_assert!(expanded.covers(mate, seen, seen.max_record_bytes, packed_bytes));
        *bounds = expanded;
        return Ok(());
    }
    Err(GrowthRefused.into())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Refill {
    Idle,
    Reading,
    WaitingForPeer,
    Failed,
}

struct PairedShape {
    bounds: StreamingBounds,
    observed: [Option<MateObservation>; 2],
    refills: [Refill; 2],
}

struct PairedAdmission {
    shape: Mutex<PairedShape>,
    boundary: Condvar,
}

struct RefillGuard<'a> {
    paired: &'a PairedAdmission,
    mate: usize,
    observed: Option<MateObservation>,
}

impl Drop for RefillGuard<'_> {
    fn drop(&mut self) {
        self.paired.finish_refill(self.mate, self.observed.take());
    }
}

impl PairedAdmission {
    fn begin_refill(&self, mate: usize) -> (StreamingBounds, RefillGuard<'_>) {
        let shape = self.shape.lock().expect("paired FASTQ shape lock");
        let mut shape = self
            .boundary
            .wait_while(shape, |shape| {
                shape.refills[1 - mate] == Refill::WaitingForPeer
            })
            .expect("paired FASTQ shape lock");
        shape.refills[mate] = Refill::Reading;
        (
            shape.bounds,
            RefillGuard {
                paired: self,
                mate,
                observed: None,
            },
        )
    }

    fn finish_refill(&self, mate: usize, observed: Option<MateObservation>) {
        let mut shape = self
            .shape
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // An unsuccessful refill can retain scratch absent from its observation.
        shape.refills[mate] = if let Some(observed) = observed {
            shape.observed[mate] = Some(observed);
            Refill::Idle
        } else {
            Refill::Failed
        };
        if shape.refills[1 - mate] == Refill::WaitingForPeer {
            self.boundary.notify_all();
        }
    }

    fn release_record_buffer(&self, mate: usize) {
        let mut shape = self.shape.lock().expect("paired FASTQ shape lock");
        debug_assert!(shape.refills[mate] == Refill::Idle);
        if let Some(observed) = &mut shape.observed[mate] {
            observed.summary.max_record_bytes = 0;
        }
    }

    fn resize(
        &self,
        mate: usize,
        seen: &FastqSummary,
        admit: impl Fn(Option<&MateObservation>, bool, &mut StreamingBounds) -> Result<bool>,
    ) -> Result<Option<StreamingBounds>> {
        let peer = 1 - mate;
        let attempt = |shape: &mut PairedShape| {
            // Keep a released allowance visible even if the pending growth fails.
            admit(
                shape.observed[peer].as_ref(),
                matches!(shape.refills[peer], Refill::Idle | Refill::WaitingForPeer),
                &mut shape.bounds,
            )
        };
        let mut shape = self.shape.lock().expect("paired FASTQ shape lock");
        let mut admitted = attempt(&mut shape)?;
        if !admitted && shape.refills[peer] == Refill::Reading {
            // A reader pauses before the next allocation or handoff. Its
            // requested prefix bounds all that it can occupy while waiting.
            // The peer may grow against that prefix without waiting in turn.
            shape.observed[mate] = Some(MateObservation {
                summary: seen.clone(),
                finished: false,
            });
            shape.refills[mate] = Refill::WaitingForPeer;
            shape = self
                .boundary
                .wait_while(shape, |shape| shape.refills[peer] == Refill::Reading)
                .expect("paired FASTQ shape lock");
            shape.refills[mate] = Refill::Reading;
            self.boundary.notify_all();
            if shape.refills[peer] == Refill::Idle {
                admitted = attempt(&mut shape)?;
            }
        }
        Ok(admitted.then_some(shape.bounds))
    }
}

pub(crate) struct DecodeBudget<'a> {
    limit: Option<u64>,
    decoded: AtomicU64,
    normalized: AtomicU64,
    scratch: [AtomicU64; 2],
    admit: Option<&'a RecordAdmission<'a>>,
    paired: Option<PairedAdmission>,
    release: Option<&'a ScratchRelease<'a>>,
}
impl<'a> DecodeBudget<'a> {
    pub(crate) fn new(limit: Option<u64>) -> Self {
        Self {
            limit,
            decoded: AtomicU64::new(0),
            normalized: AtomicU64::new(0),
            scratch: Default::default(),
            admit: None,
            paired: None,
            release: None,
        }
    }

    /// Keep both readers' allowances and refill boundaries under one lock.
    pub(crate) fn with_paired_shape(mut self, bounds: StreamingBounds) -> Self {
        self.paired = Some(PairedAdmission {
            shape: Mutex::new(PairedShape {
                bounds,
                observed: [None, None],
                refills: [Refill::Idle; 2],
            }),
            boundary: Condvar::new(),
        });
        self
    }

    /// Admit normalized volume and scratch for preprocessing's single reader
    /// thread. Partial records ask only for scratch at their current wire size.
    pub(crate) fn with_admission(mut self, admit: &'a RecordAdmission<'a>) -> Self {
        self.admit = Some(admit);
        self
    }

    pub(crate) fn with_scratch_release(mut self, release: &'a ScratchRelease<'a>) -> Self {
        self.release = Some(release);
        self
    }

    fn reclaim_record_buffer(
        &self,
        mate: usize,
        sequence: usize,
    ) -> Result<Option<StreamingBounds>> {
        let Some(release) = self.release else {
            return Ok(None);
        };
        if let Some(paired) = &self.paired {
            let mut shape = paired.shape.lock().expect("paired FASTQ shape lock");
            if let Some(bounds) = release(mate, sequence)? {
                shape.bounds = bounds;
            }
            return Ok(None); // Both readers obtain the shared bounds at begin_refill.
        }
        release(mate, sequence)
    }

    fn reserve_record_buffer(&self, mate: usize, bytes: u64) -> Result<()> {
        self.admit_record(mate, bytes, None)
    }

    fn release_record_buffer(&self, mate: usize) {
        if self.admit.is_some() {
            self.scratch[mate].store(0, Ordering::Relaxed);
        }
        if let Some(paired) = &self.paired {
            paired.release_record_buffer(mate);
        }
    }

    fn admit_record(
        &self,
        mate: usize,
        wire: u64,
        completed: Option<(u64, &FastqSummary)>,
    ) -> Result<()> {
        let Some(admit) = self.admit else {
            return Ok(());
        };
        let (normalized, progress) = if let Some((bytes, progress)) = completed {
            let previous = self
                .normalized
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |seen| {
                    seen.checked_add(bytes)
                })
                .map_err(|_| anyhow!("normalized FASTQ byte count overflows"))?;
            (previous + bytes, Some(progress))
        } else {
            (self.normalized.load(Ordering::Relaxed), None)
        };
        let mut scratch = self
            .scratch
            .each_ref()
            .map(|bytes| bytes.load(Ordering::Relaxed));
        if wire > scratch[mate] {
            self.scratch[mate].store(wire, Ordering::Relaxed);
            scratch[mate] = wire;
        }
        admit(mate, normalized, wire, scratch, progress)
    }

    fn count(
        &self,
        mate: usize,
        wire: u64,
        normalized: u64,
        progress: &FastqSummary,
    ) -> Result<()> {
        if let Some(limit) = self.limit {
            self.decoded
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |seen| {
                    seen.checked_add(wire).filter(|&total| total <= limit)
                })
                .map_err(|_| super::decoded_limit_exceeded(limit))?;
        }
        self.admit_record(mate, wire, Some((normalized, progress)))
    }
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
mod tests {
    use super::*;
    use crate::fastq::{fixture_file, fixture_mates, gzip_fixture};
    use rnaa_storage::error::condition;
    use rnaa_storage::{ArtifactKind, LibraryLayout};
    use std::fs;

    #[test]
    fn compact_replay_counts_original_normalized_bytes_and_keeps_unsampled_records() -> Result<()> {
        let root = tempfile::tempdir()?;
        let first = "@first\nACGT\n+\nIIII\n";
        let last = "@last\nGTAC\n+\nIIII\n";
        let expanded = format!(
            "@second {}\r\nCGTA\r\n+note\r\nIIII\r\n",
            "H".repeat(70 * 1024)
        );
        let original = format!("{first}{expanded}{last}");
        let whole_prefix = first.len() + expanded.len() - 4;
        let (layout, files) = fixture_mates(root.path(), "fastq", &[&original])?;
        let fence = Fence::never();
        let sources = FastqInputs::fixture(layout, &files)?;
        let bounds = StreamingBounds {
            max_mate_record_bytes: [128 * 1024; 2],
            ..StreamingBounds::typical(false, 3)
        };
        let compact = "@\nCGTA\n+\nIIII\n";
        let expected = format!("{first}{compact}{last}");
        for (limit, sampled) in [
            (whole_prefix - 1, first),
            (whole_prefix, &expected[..first.len() + compact.len()]),
        ] {
            let budget = DecodeBudget::new(None);
            let mut reader =
                CheckedFastq::new(&sources, 0, bounds, &budget, &fence).elide_metadata(true);
            let mut replay = reader.replay_prefix(limit as u64)?;
            assert_eq!(replay, sampled.as_bytes());
            reader.read_to_end(&mut replay)?;
            assert_eq!(replay, expected.as_bytes());
            let (summary, _) = reader.finish_mate()?;
            assert_eq!(summary.fragments, 3);
            assert_eq!(
                summary.r1_normalized_bytes,
                (whole_prefix + last.len()) as u64
            );
        }
        Ok(())
    }

    #[test]
    fn packed_growth_tracks_each_batch_and_includes_the_temporary_newline() -> Result<()> {
        let mut summary = FastqSummary::default();
        let mut batch = PackedBatch::default();
        for (size, growth) in [
            (599, 0),
            (1, 600),
            (599, 600),
            (601, 2402),
            (10, 2402),
            (200, 2402),
        ] {
            summary.note_packed(0, size, 2, &mut batch)?;
            assert_eq!(summary.mate_packed_growth_bytes, [Some(growth), None]);
            summary.fragments += 1;
        }
        assert_eq!(summary.max_mate_packed_bytes[0], 1200);
        Ok(())
    }

    #[test]
    fn only_an_idle_mate_can_lose_unused_allowance_before_its_next_refill() -> Result<()> {
        let root = tempfile::tempdir()?;
        let first = format!(
            "@r1/1 {}\nACGT\n+\nIIII\n@r2/1 {}\nACGT\n+\nIIII\n",
            "H".repeat(144 * 1024),
            "H".repeat(192 * 1024),
        );
        let (layout, files) =
            fixture_mates(root.path(), "fastq", &[&first, "@r1/2\nACGT\n+\nIIII\n"])?;
        let fence = Fence::never();
        let sources = FastqInputs::fixture(layout, &files)?;
        let bounds = StreamingBounds {
            min_mate_sequence_bytes: [1; 2],
            max_mate_record_bytes: [256 * 1024, 7],
            ..StreamingBounds::typical(true, 2)
        };
        for peer_active in [false, true] {
            let admit = |mate,
                         seen: &FastqSummary,
                         _,
                         other: Option<&MateObservation>,
                         reclaim,
                         current: &mut StreamingBounds| {
                if mate == 1 {
                    let peer = other.context("first mate has already forwarded a record")?;
                    assert_eq!(peer.summary.fragments, 1);
                    assert_eq!(reclaim, !peer_active);
                    let first_limit = if reclaim {
                        peer.summary.max_record_bytes
                    } else {
                        bounds.max_mate_record_bytes[0]
                    };
                    *current = StreamingBounds {
                        max_mate_record_bytes: [first_limit, 4096],
                        ..bounds
                    };
                    return Ok(true);
                }
                assert_eq!(seen.fragments, 1);
                assert!(seen.max_record_bytes > 0);
                Ok(false)
            };
            let budget = DecodeBudget::new(None).with_paired_shape(bounds);
            let stream = |mate| {
                CheckedFastq::new(&sources, mate, bounds, &budget, &fence)
                    .with_shape_admission(super::super::mapper_batch_records(true), Some(&admit))
            };
            let mut first = stream(0);
            let bytes = first.fill_buf()?.len();
            assert!(bytes > 144 * 1024);
            let paired = budget.paired.as_ref().unwrap();
            let record_bound = || {
                paired.shape.lock().unwrap().observed[0]
                    .as_ref()
                    .unwrap()
                    .summary
                    .max_record_bytes
            };
            first.consume(bytes - 1);
            assert_eq!(record_bound(), bytes as u64);
            first.consume(1);
            assert_eq!(record_bound(), 0);
            assert_eq!(first.progress.observed.max_record_bytes, bytes as u64);
            let peer = peer_active.then(|| paired.begin_refill(0).1);
            let mut second = stream(1);
            assert!(!second.fill_buf()?.is_empty());
            drop(peer);
            assert_eq!(first.fill_buf().is_err(), !peer_active);
            assert_eq!(first.outside_envelope(), !peer_active);
        }
        Ok(())
    }

    #[test]
    fn paired_growth_retries_after_a_refill_and_accounts_for_a_paused_peer() -> Result<()> {
        use std::{sync::mpsc, thread, time::Duration};

        let bounds = StreamingBounds::typical(true, 1);
        let expanded = StreamingBounds {
            max_fragments: 2,
            ..bounds
        };
        let released = StreamingBounds {
            max_mate_record_bytes: [1024; 2],
            ..bounds
        };
        let seen = FastqSummary {
            max_record_bytes: 8192,
            ..Default::default()
        };
        for (peer_grows, fits) in [(false, true), (true, true), (true, false)] {
            let budget = DecodeBudget::new(None).with_paired_shape(bounds);
            let paired = budget.paired.as_ref().unwrap();
            let (_, _first) = paired.begin_refill(0);
            let (_, mut peer) = paired.begin_refill(1);
            let (waiting, notified) = mpsc::channel();
            let seen = &seen;
            thread::scope(|scope| -> Result<()> {
                let first = scope.spawn(move || {
                    paired.resize(0, seen, |observation, reclaim, bounds| {
                        if reclaim {
                            assert!(observation.is_some());
                            *bounds = expanded;
                            Ok(true)
                        } else {
                            waiting.send(())?;
                            Ok(false)
                        }
                    })
                });
                notified.recv_timeout(Duration::from_secs(5))?;
                if peer_grows {
                    let resized = paired.resize(1, seen, |observation, reclaim, bounds| {
                        assert!(reclaim);
                        assert_eq!(observation.unwrap().summary.max_record_bytes, 8192);
                        *bounds = if fits { expanded } else { released };
                        Ok(fits)
                    })?;
                    assert!(resized == fits.then_some(expanded));
                }
                if fits {
                    peer.observed = Some(MateObservation {
                        summary: FastqSummary::default(),
                        finished: false,
                    });
                }
                drop(peer);
                assert!(first.join().unwrap()? == fits.then_some(expanded));
                assert!(paired.begin_refill(1).0 == if fits { expanded } else { released });
                Ok(())
            })?;
        }
        Ok(())
    }

    #[test]
    fn quantification_streams_long_identifiers_and_descriptions() -> Result<()> {
        let root = tempfile::tempdir()?;
        let name = "long".repeat(18 * 1024);
        let left = format!(
            "@{name}/1 {}🧬\r\nA\r\n+{}\r\nI",
            "x".repeat(8182),
            "p".repeat(96 * 1024)
        );
        let right = format!("@{name}/2\nT\n+\nI\n");
        let (layout, files) = fixture_mates(root.path(), "fastq", &[left.as_str(), &right])?;
        let sources = FastqInputs::fixture(layout, &files)?;
        let fence = Fence::never();
        let budget = DecodeBudget::new(None);
        let read = |elide, bounds| -> Result<_> {
            let mut first =
                CheckedFastq::new(&sources, 0, bounds, &budget, &fence).elide_metadata(elide);
            let mut second =
                CheckedFastq::new(&sources, 1, bounds, &budget, &fence).elide_metadata(elide);
            let mut bytes = Vec::new();
            first.read_to_end(&mut bytes)?;
            io::copy(&mut second, &mut io::sink())?;
            Ok((first.finish(Some(second))?, bytes))
        };
        let (expected, _) = read(false, StreamingBounds::unlimited(true))?;
        let (actual, bytes) = read(
            true,
            StreamingBounds {
                max_mate_record_bytes: [32; 2],
                ..StreamingBounds::unlimited(true)
            },
        )?;
        assert_eq!(bytes, b"@\nA\n+\nI\n");
        assert_eq!(actual, expected);
        Ok(())
    }

    #[test]
    fn oversized_metadata_has_bounded_scratch_before_and_after_handoff() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq");
        let read = format!(
            "@{}\nA\n+{}\nI\n",
            "H".repeat(BUFFER_BYTES),
            "P".repeat(BUFFER_BYTES)
        );
        let files = [fixture_file(path, ArtifactKind::FastqSingle, &read)?];
        let fence = Fence::never();
        let sources = FastqInputs::fixture(LibraryLayout::Single, &files)?;
        let bounds = StreamingBounds {
            max_mate_record_bytes: [4096; 2],
            ..StreamingBounds::typical(false, 1)
        };
        let deny = |mate,
                    shape: &FastqSummary,
                    packed_bytes,
                    _: Option<&MateObservation>,
                    _,
                    _: &mut StreamingBounds| {
            assert_eq!(mate, 0);
            assert_eq!(shape.fragments, 0);
            assert_eq!(packed_bytes, 0);
            assert!(shape.max_record_bytes > bounds.max_mate_record_bytes[0]);
            Ok(false)
        };
        let budget = DecodeBudget::new(None);
        let mut mate = CheckedFastq::new(&sources, 0, bounds, &budget, &fence)
            .with_shape_admission(4096, Some(&deny));
        assert!(mate.fill_buf().is_err());
        assert!(mate.outside_envelope());
        assert_eq!(mate.record.lines[0].capacity(), 0);
        let admit = |_, _, _, _, _: Option<&FastqSummary>| Ok(());
        let budget = DecodeBudget::new(None).with_admission(&admit);
        let mut mate = CheckedFastq::new(
            &sources,
            0,
            StreamingBounds::typical(false, 1),
            &budget,
            &fence,
        );
        assert_eq!(mate.fill_buf()?, read.as_bytes());
        assert!(mate.record.lines[0].capacity() <= RETAINED_METADATA_BYTES);
        assert!(mate.record.lines[2].capacity() <= RETAINED_METADATA_BYTES);
        mate.consume(read.len() - 1);
        assert_eq!(budget.scratch[0].load(Ordering::Relaxed), read.len() as u64);
        mate.consume(1);
        assert_eq!(budget.scratch[0].load(Ordering::Relaxed), 0);
        assert!(mate.fill_buf()?.is_empty());
        assert!(mate.output.capacity() <= 2 * BUFFER_BYTES);
        assert_eq!(mate.finish(None)?.fragments, 1);
        Ok(())
    }

    #[test]
    fn streaming_bounds_stop_records_before_handoff() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq");
        let reads = b"@first\nA\n+\nI\n@outside_budget\nT\n+\nI\n";
        let files = [fixture_file(path, ArtifactKind::FastqSingle, reads)?];
        let fence = Fence::never();
        let sources = FastqInputs::fixture(LibraryLayout::Single, &files)?;
        let first = b"@first\nA\n+\nI\n";
        for (bounds, expected_condition) in [
            (StreamingBounds::typical(false, 1), None),
            (
                StreamingBounds {
                    decoded_bytes: [Some(first.len() as u64); 2],
                    ..StreamingBounds::typical(false, 2)
                },
                Some(Condition::ResourceRefused),
            ),
        ] {
            let budget = DecodeBudget::new(None);
            let mut mate = CheckedFastq::new(&sources, 0, bounds, &budget, &fence);
            let mut forwarded = Vec::new();
            assert!(mate.read_to_end(&mut forwarded).is_err());
            assert!(first.starts_with(&forwarded));
            assert_eq!(mate.outside_envelope(), expected_condition.is_none());
            assert_eq!(
                mate.take_input_error().as_ref().and_then(condition),
                expected_condition
            );
        }
        Ok(())
    }

    #[test]
    fn packed_sequence_admission_tracks_batches_across_lanes() -> Result<()> {
        let root = tempfile::tempdir()?;
        let files = [
            ("a.fastq", "@one\nAAA\n+\nIII\n"),
            (
                "b.fastq",
                "@two\r\nTT\r\n+\r\nII\r\n@three\nCCCC\n+\nIIII\n@four\nGG\n+\nII",
            ),
        ]
        .map(|(name, text)| fixture_file(root.path().join(name), ArtifactKind::FastqSingle, text));
        let [first, second] = files;
        let fence = Fence::never();
        let sources = FastqInputs::fixture(LibraryLayout::Single, &[first?, second?])?;
        let bounds = StreamingBounds {
            max_mate_packed_bytes: [5; 2],
            ..StreamingBounds::typical(false, 4)
        };
        let calls = AtomicU64::new(0);
        let grow = |mate,
                    seen: &FastqSummary,
                    bytes,
                    _: Option<&MateObservation>,
                    _,
                    current: &mut StreamingBounds| {
            assert_eq!(mate, 0);
            assert_eq!((seen.fragments, bytes), (4, 6));
            calls.fetch_add(1, Ordering::Relaxed);
            *current = StreamingBounds {
                max_mate_packed_bytes: [bytes; 2],
                ..bounds
            };
            Ok(true)
        };
        let budget = DecodeBudget::new(None);
        let mut reader = CheckedFastq::new(&sources, 0, bounds, &budget, &fence)
            .with_shape_admission(2, Some(&grow));
        let mut forwarded = String::new();
        reader.read_to_string(&mut forwarded)?;
        assert_eq!(
            forwarded,
            "@one\nAAA\n+\nIII\n@two\nTT\n+\nII\n@three\nCCCC\n+\nIIII\n@four\nGG\n+\nII\n"
        );
        assert_eq!(reader.finish(None)?.fragments, 4);
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        Ok(())
    }

    #[test]
    fn streaming_limits_wire_bytes_and_admits_normalized_records_across_both_mates() -> Result<()> {
        let root = tempfile::tempdir()?;
        let fence = Fence::never();
        let mut files = Vec::new();
        for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
            let path = root.path().join(format!("reads_R{mate}.fastq"));
            let record = format!("@read/{mate}\n{}\n+\n{}", "A".repeat(100), "I".repeat(100));
            let record = if mate == 1 {
                format!("{record}\n").replace('\n', "\r\n")
            } else {
                record
            };
            files.push(fixture_file(path, kind, &record)?);
        }
        let wire_bytes = files[0].bytes + files[1].bytes;
        let first_normalized = files[0].bytes - 4;
        let second_normalized = files[1].bytes + 1;
        for accepted in [true, false] {
            let limits = FastqLimits {
                max_decoded_bytes: Some(wire_bytes - u64::from(!accepted)),
                ..Default::default()
            };
            let sources = FastqInputs::capture(LibraryLayout::Paired, &files, limits, &fence)?;
            let observations = Mutex::new(Vec::new());
            let admit = |mate, normalized, wire, _scratch, progress: Option<&FastqSummary>| {
                if let Some(progress) = progress {
                    observations
                        .lock()
                        .unwrap()
                        .push((mate, normalized, wire, progress.fragments));
                }
                Ok(())
            };
            let budget = DecodeBudget::new(limits.max_decoded_bytes).with_admission(&admit);
            let mode = StreamingBounds::typical(true, 1);
            let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
            let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
            assert_eq!(io::copy(&mut first, &mut io::sink())?, first_normalized);
            let mut expected = vec![(0, first_normalized, files[0].bytes, 1)];
            let result = io::copy(&mut second, &mut io::sink());
            if accepted {
                assert_eq!(result?, second_normalized);
                assert_eq!(first.finish(Some(second))?.decoded_bytes, wire_bytes);
                expected.push((1, first_normalized + second_normalized, files[1].bytes, 1));
            } else {
                assert!(result.is_err());
                let error = second.take_input_error().context("missing stream error")?;
                assert_eq!(condition(&error), Some(Condition::ResourceRefused));
                assert!(!second.outside_envelope());
            }
            assert_eq!(*observations.lock().unwrap(), expected);
        }
        Ok(())
    }

    #[test]
    fn streams_mixed_paired_lanes_and_rechecks_ordered_ids() -> Result<()> {
        let root = tempfile::tempdir()?;
        let fence = Fence::never();
        let mut files = Vec::new();
        let record = |id, mate| format!("@lane{id}/{mate}\r\nACGT\r\n+\r\nIIII");
        for lane in [1, 2] {
            for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
                let suffix = if lane == 1 { "fastq.gz" } else { "fastq" };
                let path = root.path().join(format!("L{lane}_R{mate}.{suffix}"));
                let bytes = if lane == 1 {
                    gzip_fixture(record(1, mate))?
                } else {
                    [record(2, mate), record(3, mate)].join("\r\n").into_bytes()
                };
                files.push(fixture_file(path, kind, bytes)?);
            }
        }
        let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
        let mode = StreamingBounds::typical(true, 3);
        let mode = StreamingBounds {
            min_mate_sequence_bytes: [1; 2],
            ..mode
        };
        let budget = DecodeBudget::new(None);
        let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
        let mut a = String::new();
        let mut b = String::new();
        first.read_to_string(&mut a)?;
        second.read_to_string(&mut b)?;
        for (mate, reads) in [(1, a), (2, b)] {
            let expected: String = (1..=3)
                .map(|id| format!("@lane{id}/{mate}\nACGT\n+\nIIII\n"))
                .collect();
            assert_eq!(reads, expected);
        }
        first.finish(Some(second))?;

        // Keep the same shape and change an ID, then restore the ID order
        // while moving one record to a different lane. Both must fail pairing.
        for (first_ids, second_ids) in [(vec![1], vec![9, 3]), (vec![1, 2], vec![3])] {
            let lane = |ids: Vec<i32>| {
                ids.into_iter()
                    .map(|id| record(id, 2))
                    .collect::<Vec<_>>()
                    .join("\r\n")
            };
            fs::write(&files[1].path, gzip_fixture(lane(first_ids))?)?;
            fs::write(&files[3].path, lane(second_ids))?;
            let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
            let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
            let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
            io::copy(&mut first, &mut io::sink())?;
            io::copy(&mut second, &mut io::sink())?;
            let error = first.finish(Some(second)).unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InvalidInput));
        }
        Ok(())
    }
}
