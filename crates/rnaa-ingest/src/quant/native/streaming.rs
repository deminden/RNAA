//! Expand the run claim before either mate is handed to the mapper.
use super::*;
use crate::fastq::{
    MAX_FRAGMENTS, MateObservation, NORMALIZER_BYTES_PER_RECORD_BYTE, grow_bound, reduced_scratch,
};
use resources::{MAX_PACKED_SEQUENCE_BYTES, QuantResources};
use rnaa_storage::{memory_turn, process_memory, resources::ResourceReservation};
use std::{
    sync::Mutex,
    time::{Duration, Instant},
};

struct Admission<'a> {
    plan: &'a RunPlan,
    capacity: u64,
    timeout: Duration,
    bounds: StreamingBounds,
    retry: Option<StreamingBounds>,
    release_scratch: bool,
    last_release: [Option<Instant>; 2],
    estimate: QuantResources,
    reservation: &'a mut ResourceReservation,
    fence: &'a Fence<'a>,
}

impl Admission<'_> {
    fn release_record(
        &mut self,
        mate: usize,
        sequence_bytes: usize,
    ) -> Result<Option<StreamingBounds>> {
        // The mapper keeps sequence batches. Only the consumed decoder
        // scratch can shrink, and sequence/quality line storage may persist.
        let Some(retained) = reduced_scratch(
            self.bounds.max_mate_record_bytes[mate],
            sequence_bytes as u64,
            self.last_release[mate],
        ) else {
            return Ok(None);
        };
        self.fence.check_now()?;
        let mut next = self.bounds;
        next.max_mate_record_bytes[mate] = retained;
        if let Some(estimate) = self.estimate(next)
            && self.admit(next, estimate)?
        {
            self.last_release[mate] = Some(Instant::now());
            return Ok(Some(next));
        }
        Ok(None)
    }

    /// The threads of the claim stay as they are.
    fn request(&self, estimate: &QuantResources) -> rnaa_storage::resources::ResourceRequest {
        let claimed = &self.reservation.snapshot().requested;
        let mut request = estimate.run_request(&claimed.disks[0].path);
        request.cpu_threads = claimed.cpu_threads;
        request
    }

    fn estimate(&self, bounds: StreamingBounds) -> Option<QuantResources> {
        QuantResources::streaming_estimate(
            &self.plan.index_plan,
            &self.plan.inputs,
            self.estimate.threads,
            self.estimate.match_cache_bytes,
            bounds,
        )
        .ok()
        .filter(|estimate| estimate.resident_fits(self.capacity))
    }

    fn resize(&mut self, next: StreamingBounds, mate: usize, record_target: u64) -> Result<bool> {
        let Some(estimate) = self.estimate(next) else {
            return Ok(false);
        };
        let record_bytes = next.max_mate_record_bytes[mate];
        if record_target > record_bytes {
            // Only the decoder's scratch allowance grows with the record
            // envelope. Use spare capacity to cover later buffer refills.
            let spare = self.capacity - estimate.index_resident_bytes - estimate.run_memory_bytes;
            let mut padded = next;
            padded.max_mate_record_bytes[mate] = record_target
                .min(record_bytes.saturating_add(spare / NORMALIZER_BYTES_PER_RECORD_BYTE));
            if padded != next
                && let Some(padded_estimate) = self.estimate(padded)
                && self.admit(padded, padded_estimate)?
            {
                return Ok(true);
            }
        }
        self.admit(next, estimate)
    }

    fn admit(&mut self, next: StreamingBounds, estimate: QuantResources) -> Result<bool> {
        if estimate.run_memory_bytes != self.estimate.run_memory_bytes
            || estimate.output_bytes != self.estimate.output_bytes
        {
            // The mapper has yet to write its payload, so the disk promise is unspent.
            let request = self.request(&estimate);
            if self
                .reservation
                .try_resize_retaining_disk(request)?
                .is_some()
            {
                return Ok(false);
            }
        }
        self.bounds = next;
        self.estimate = estimate;
        Ok(true)
    }

    fn wait_for_growth(&mut self, mate: usize, next: StreamingBounds) -> Result<bool> {
        let Some(estimate) = self.estimate(next) else {
            return Ok(false);
        };
        if self.release_scratch {
            let retained = self.waiting_bounds(next);
            if let Some(mut paused) = self.estimate(retained) {
                // The waiting reader cannot allocate or copy its next record
                // until this call succeeds. The other mate and each mapper
                // worker retain their live buffer allowances.
                paused.run_memory_bytes -=
                    QuantResources::decoder_record_bytes(&self.plan.inputs, retained)[mate];
                if paused.run_memory_bytes < self.estimate.run_memory_bytes {
                    self.fence.check_now()?;
                    self.admit(retained, paused)?;
                }
            }
        }
        let request = self.request(&estimate);
        // Serial mapping has no workers running while the decoder waits.
        let idle_cpu_threads = u64::from(estimate.threads == 1);
        let denied = self.reservation.try_grow_memory(
            request,
            self.timeout,
            self.fence,
            idle_cpu_threads,
        )?;
        if denied.is_some() {
            return Ok(false);
        }
        self.bounds = next;
        self.estimate = estimate;
        Ok(true)
    }

    fn waiting_bounds(&self, next: StreamingBounds) -> StreamingBounds {
        let mut retained = self.bounds;
        for mate in 0..2 {
            // The pending refill promises at least the scratch still live.
            retained.max_mate_record_bytes[mate] =
                retained.max_mate_record_bytes[mate].min(next.max_mate_record_bytes[mate]);
            if self.estimate.threads == 1 {
                // The serial mapper has no in-flight jobs. Both shapes cover
                // the prefix already passed to it, so retain their common
                // bounds without pricing the pending allocation early.
                retained.max_mate_sequence_bytes[mate] =
                    retained.max_mate_sequence_bytes[mate].min(next.max_mate_sequence_bytes[mate]);
                retained.max_mate_packed_bytes[mate] =
                    retained.max_mate_packed_bytes[mate].min(next.max_mate_packed_bytes[mate]);
                let prior = retained.max_mate_packed_growth_bytes[mate];
                retained.max_mate_packed_growth_bytes[mate] =
                    match (prior, next.max_mate_packed_growth_bytes[mate]) {
                        (Some(a), Some(b)) => Some(a.min(b)),
                        (a, b) => a.or(b),
                    };
            }
        }
        if self.estimate.threads == 1 {
            retained.max_fragments = retained.max_fragments.min(next.max_fragments);
        }
        retained
    }

    fn decide(
        &mut self,
        mate: usize,
        seen: &FastqSummary,
        packed: u64,
        other: Option<&MateObservation>,
        reclaim_peer: bool,
        bounds: &mut StreamingBounds,
    ) -> Result<bool> {
        let result = self.grow(mate, seen, packed, other, reclaim_peer);
        *bounds = self.bounds;
        result
    }

    fn prefix_bounds(
        &self,
        mate: usize,
        seen: &FastqSummary,
        other: Option<&MateObservation>,
    ) -> StreamingBounds {
        let mut bounds = self.bounds;
        observe_mate(&mut bounds, mate, seen);
        bounds.max_fragments = seen.fragments.max(1);
        if seen.paired {
            observe_peer(&mut bounds, 1 - mate, seen.fragments, other);
        }
        bounds
    }

    fn grow(
        &mut self,
        mate: usize,
        seen: &FastqSummary,
        packed_bytes: u64,
        other: Option<&MateObservation>,
        reclaim_peer: bool,
    ) -> Result<bool> {
        if seen.fragments > MAX_FRAGMENTS {
            return Err(Condition::ResourceRefused
                .with_message("quant run exceeds the engine's 32-bit EC counter limit"));
        }
        if packed_bytes > MAX_PACKED_SEQUENCE_BYTES {
            return Err(Condition::ResourceRefused.with_message(
                "quant FASTQ batch exceeds the engine's 32-bit sequence span; shorter read batches require engine support",
            ));
        }
        let finished = other.filter(|other| other.finished);
        if finished.is_some_and(|other| seen.fragments > other.summary.fragments) {
            return Err(Condition::InvalidInput
                .with_message("paired FASTQ mates contain different numbers of records"));
        }
        let previous = self.bounds;
        if previous.covers(mate, seen, seen.max_record_bytes, packed_bytes) {
            return Ok(true);
        }
        let mut needed = StreamingBounds {
            max_fragments: previous.max_fragments.max(seen.fragments),
            ..previous
        };
        // Size the sampling window from this mate's observed minimum.
        // A later short read must pass admission before reaching the mapper.
        needed.min_mate_sequence_bytes[mate] = seen.min_sequence_bytes;
        let maximum = previous.max_mate_sequence_bytes[mate];
        needed.max_mate_sequence_bytes[mate] = maximum.max(seen.max_sequence_bytes);
        let packed = previous.max_mate_packed_bytes[mate];
        needed.max_mate_packed_bytes[mate] = packed.max(packed_bytes);
        let growth = previous.max_mate_packed_growth_bytes[mate];
        needed.max_mate_packed_growth_bytes[mate] =
            growth.map(|limit| limit.max(seen.mate_packed_growth_bytes[mate].unwrap_or(0)));
        let record = previous.max_mate_record_bytes[mate];
        needed.max_mate_record_bytes[mate] = record.max(seen.max_record_bytes);
        let record_limits = self.plan.inputs.mate_record_bytes_upper();
        let record_limit = record_limits[mate];
        let fragment_limit = self.plan.inputs.fragments_upper().clamp(1, MAX_FRAGMENTS);
        if needed.max_mate_record_bytes[mate] > record_limit
            || !needed.covers(mate, seen, seen.max_record_bytes, packed_bytes)
        {
            return Err(Condition::ResourceRefused
                .with_message("quant FASTQ exceeds its captured input bounds"));
        }
        let record_target = if needed.max_mate_record_bytes[mate] > record {
            record.saturating_mul(2).min(record_limit)
        } else {
            0
        };
        let mut next = StreamingBounds {
            max_fragments: grow_bound(
                previous.max_fragments,
                needed.max_fragments,
                fragment_limit.max(needed.max_fragments),
            ),
            ..needed
        };
        next.max_mate_sequence_bytes[mate] = grow_bound(
            maximum as u64,
            needed.max_mate_sequence_bytes[mate] as u64,
            self.plan.inputs.limits.max_line_bytes as u64,
        ) as usize;
        next.max_mate_packed_bytes[mate] = grow_bound(
            packed,
            needed.max_mate_packed_bytes[mate],
            MAX_PACKED_SEQUENCE_BYTES,
        );
        if let (Some(previous), Some(required)) =
            (growth, needed.max_mate_packed_growth_bytes[mate])
        {
            next.max_mate_packed_growth_bytes[mate] =
                Some(grow_bound(previous, required, u64::MAX));
        }
        if self.resize(next, mate, record_target)?
            || (next != needed && self.resize(needed, mate, record_target)?)
        {
            return Ok(true);
        }
        self.retry_observed(needed, mate, seen, other, reclaim_peer, record_target)
    }

    fn retry_observed(
        &mut self,
        needed: StreamingBounds,
        mate: usize,
        seen: &FastqSummary,
        other: Option<&MateObservation>,
        reclaim_peer: bool,
        record_target: u64,
    ) -> Result<bool> {
        // Reclaim speculative capacity while keeping this mate's observed
        // high-water marks, including packed buffers still in flight.
        let mut observed = needed;
        observe_mate(&mut observed, mate, seen);
        observed.min_mate_sequence_bytes[mate] = seen.min_sequence_bytes;
        let finished = other.filter(|other| other.finished);
        if !seen.paired {
            observed.max_fragments = seen.fragments.max(1);
        } else if let Some(other) = finished {
            // The authenticated mate cannot expose any larger records or
            // packed batches. Its count also bounds the unfinished mate.
            observe_mate(&mut observed, 1 - mate, &other.summary);
            observed.max_fragments = observed.max_fragments.min(other.summary.fragments);
        } else if reclaim_peer {
            // The peer is paused or between refills. Its observation covers
            // all prefetched records and any scratch it still holds.
            observe_peer(&mut observed, 1 - mate, seen.fragments, other);
        }
        let recoverable = observed != needed
            && (!reclaim_peer
                || observed.max_mate_record_bytes[1 - mate]
                    <= self.plan.inputs.mate_record_bytes_upper()[1 - mate]);
        if recoverable && self.resize(observed, mate, record_target)? {
            return Ok(true);
        }
        let prefix = self.prefix_bounds(mate, seen, other);
        if self.estimate(prefix).is_none() {
            QuantResources::streaming_estimate(
                &self.plan.index_plan,
                &self.plan.inputs,
                self.estimate.threads,
                self.estimate.match_cache_bytes,
                prefix,
            )?
            .check_resident_memory(self.capacity)
            .with_context(|| format!("after {} fragments", prefix.max_fragments))?;
        }
        // Wait only after the peer has reached a refill boundary. Keep both
        // lanes open while another run's claim drains within the wait budget.
        let candidate = if recoverable { observed } else { needed };
        if (!seen.paired || reclaim_peer || finished.is_some())
            && self.wait_for_growth(mate, candidate)?
        {
            return Ok(true);
        }
        // Prefer replaying with the largest completed record seen on each mate.
        // If those records fit only at separate refill boundaries, keep the
        // live prefix and let the reader grow and reclaim scratch as needed.
        let mut replay = prefix;
        replay.max_mate_record_bytes[mate] =
            replay.max_mate_record_bytes[mate].max(seen.max_mate_record_bytes[mate]);
        if let Some(peer) = other {
            replay.max_mate_record_bytes[1 - mate] = replay.max_mate_record_bytes[1 - mate]
                .max(peer.summary.max_mate_record_bytes[1 - mate]);
        }
        self.retry = Some(if self.estimate(replay).is_some() {
            replay
        } else {
            prefix
        });
        Ok(false)
    }
}

fn with_stream_admission<T>(
    admission: &Mutex<Admission<'_>>,
    fence: &Fence<'_>,
    run: impl FnOnce(&crate::fastq::ShapeAdmission<'_>, &ScratchRelease<'_>) -> T,
) -> T {
    let grow = |mate,
                seen: &FastqSummary,
                packed_bytes,
                other: Option<&MateObservation>,
                reclaim_peer,
                bounds: &mut StreamingBounds| {
        fence.check_now()?;
        admission.lock().expect("quant run admission lock").decide(
            mate,
            seen,
            packed_bytes,
            other,
            reclaim_peer,
            bounds,
        )
    };
    let release = |mate, sequence_bytes| {
        admission
            .lock()
            .expect("quant run admission lock")
            .release_record(mate, sequence_bytes)
    };
    run(&grow, &release)
}

fn observe_peer(
    bounds: &mut StreamingBounds,
    mate: usize,
    fragments: u64,
    peer: Option<&MateObservation>,
) {
    let empty = FastqSummary::default();
    let peer = peer.map_or(&empty, |observation| &observation.summary);
    observe_mate(bounds, mate, peer);
    bounds.max_fragments = fragments.max(peer.fragments).max(1);
}

fn observe_mate(bounds: &mut StreamingBounds, mate: usize, seen: &FastqSummary) {
    bounds.min_mate_sequence_bytes[mate] = if seen.fragments == 0 {
        usize::MAX
    } else {
        seen.min_sequence_bytes
    };
    bounds.max_mate_sequence_bytes[mate] = seen.max_sequence_bytes.max(1);
    // Sequence and quality allocations can survive a released refill. Keep
    // their bound even when this mate has no large record buffered.
    bounds.max_mate_record_bytes[mate] = seen
        .max_record_bytes
        .max((seen.max_sequence_bytes as u64).saturating_mul(2))
        .max(7);
    bounds.max_mate_packed_bytes[mate] = seen.max_mate_packed_bytes[mate].max(1);
    bounds.max_mate_packed_growth_bytes[mate] =
        seen.mate_packed_growth_bytes[mate].or_else(|| (seen.fragments == 0).then_some(0));
}

/// Stops mapping when the process itself reaches the declared memory. The
/// estimate is what depth normally needs, not a bound, whenever this is used.
struct MemoryWatch<'a> {
    resources: &'a ExecutionResources,
    throttle: rnaa_runtime::ProbeThrottle,
}

impl<'a> MemoryWatch<'a> {
    fn new(resources: &'a ExecutionResources) -> Self {
        Self {
            resources,
            throttle: rnaa_runtime::ProbeThrottle::new(Duration::from_secs(1)),
        }
    }

    /// Freed memory goes back first. If that is too little, earlier runs or those beside
    /// this one may hold the rest, and the run is repeated without them.
    fn check(&self, used: impl Fn() -> Option<u64>) -> Result<()> {
        const MIB: u64 = 1024 * 1024;
        let capacity = self.resources.limits().memory_bytes;
        let above = || used().filter(|&used| used > capacity);
        if above().is_none() {
            return Ok(());
        }
        process_memory::give_back();
        let Some(used) = above() else {
            return Ok(());
        };
        Err(memory_turn::refuse(
            self.resources,
            format_args!(
                "this process uses {} MB of the {} MB in resources.memory_mb",
                used / MIB,
                capacity / MIB
            ),
        ))
    }
}

impl rnaa_runtime::FenceProbe for MemoryWatch<'_> {
    fn probe(&self, _force: bool) -> Result<()> {
        self.throttle
            .check(|| self.check(process_memory::current_process_rss))
    }

    fn has_current_success(&self) -> bool {
        self.throttle.has_current_success()
    }
}

pub(super) fn map(
    mut index: RunLease,
    plan: &RunPlan,
    (estimate, bounds, cache): (
        QuantResources,
        StreamingBounds,
        kallistors::pseudoalign::MatchCacheAllocation,
    ),
    config: &ProjectConfig,
    resources: &ExecutionResources,
    fence: &Fence<'_>,
) -> Result<ControlFlow<StreamingBounds, MappedRun>> {
    // Strand inference owns separately admitted, byte-limited replay prefixes.
    // Only the paired trace can keep full records during mapping.
    let prefix_admitted =
        config.quant.strand == QuantStrand::Unstranded || plan.index_plan.positional;
    let release_scratch =
        prefix_admitted && !resources::paired_record_trace(plan.inputs.paired(), estimate.threads);
    let watch_memory = estimate.exceeds_in_worst_case(resources.limits().memory_bytes);
    let admission = Mutex::new(Admission {
        plan,
        capacity: resources.limits().memory_bytes,
        timeout: resources.timeout(),
        bounds,
        retry: None,
        release_scratch,
        last_release: [None; 2],
        estimate,
        reservation: &mut index.reservation,
        fence,
    });
    let watch = MemoryWatch::new(resources);
    let watch = Fence::for_probe(&watch);
    let guarded = Fence::join(fence, &watch);
    let fence = if watch_memory { &guarded } else { fence };
    let pairing_check = plan
        .assumed_pairs
        .as_ref()
        .map(|assumed| {
            let check = pairing::check(
                assumed,
                &index.index,
                &plan.inputs,
                PseudoalignOptions {
                    match_cache_size: cache.policy(),
                    ..Default::default()
                },
                config.quant.threads,
                fence,
            );
            plan.inputs.recheck_on_failure(check, fence)
        })
        .transpose()?;
    let mapped = with_stream_admission(&admission, fence, |grow, release| {
        pseudoalign(
            &index.index,
            &plan.inputs,
            bounds,
            config,
            cache.policy(),
            (Some(grow), release_scratch.then_some(release)),
            fence,
        )
    });
    fence.check_now()?;
    let Admission {
        estimate, retry, ..
    } = admission.into_inner().expect("quant run admission lock");
    let Some(((counts, orientations), fastq_execution, library_orientation)) = mapped? else {
        return Ok(ControlFlow::Break(
            retry.context("missing FASTQ prefix for quantification retry")?,
        ));
    };
    Ok(ControlFlow::Continue(MappedRun {
        index,
        estimate,
        counts,
        orientations,
        fastq_execution,
        library_orientation,
        pairing_check,
    }))
}

#[cfg(test)]
mod tests;
