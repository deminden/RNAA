//! Expand the run claim before either mate is handed to the mapper.
use super::*;
use crate::fastq::{
    MAX_FRAGMENTS, MateObservation, NORMALIZER_BYTES_PER_RECORD_BYTE, grow_bound, reduced_scratch,
};
use resources::{MAX_PACKED_SEQUENCE_BYTES, QuantResources};
use rnaa_storage::resources::ResourceReservation;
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
            let output = &self.reservation.snapshot().requested.disks[0].path;
            let request = estimate.run_request(output);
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
        let output = &self.reservation.snapshot().requested.disks[0].path;
        let request = estimate.run_request(output);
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
struct MemoryWatch {
    capacity: u64,
    throttle: rnaa_runtime::ProbeThrottle,
}

impl MemoryWatch {
    fn new(capacity: u64) -> Self {
        Self {
            capacity,
            throttle: rnaa_runtime::ProbeThrottle::new(Duration::from_secs(1)),
        }
    }

    fn check(&self, used: Option<u64>) -> Result<()> {
        const MIB: u64 = 1024 * 1024;
        match used {
            Some(used) if used > self.capacity => {
                Err(rnaa_storage::error::needs(Condition::ResourceRefused.with_message(format_args!(
                    "quantification reached its memory limit: this process uses {} MB of the {} MB in resources.memory_mb; raise the limit or run fewer samples at once (quant.workers)",
                    used / MIB,
                    self.capacity / MIB
                )), rnaa_storage::error::Need::Resource("memory")))
            }
            _ => Ok(()),
        }
    }
}

impl rnaa_runtime::FenceProbe for MemoryWatch {
    fn probe(&self, _force: bool) -> Result<()> {
        self.throttle
            .check(|| self.check(rnaa_storage::process_memory::current_process_rss()))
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
    let watch = MemoryWatch::new(resources.limits().memory_bytes);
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
mod tests {
    use super::*;
    use crate::{
        fastq::{FastqLimits, fixture_mates},
        quant::index_group::{test_context, test_reference},
    };
    use rnaa_storage::resources::ResourceRequest;

    const MIB: u64 = 1024 * 1024;

    #[test]
    fn watched_mapping_stops_only_at_the_declared_memory() {
        let watch = MemoryWatch::new(100 * MIB);
        for used in [None, Some(0), Some(100 * MIB)] {
            watch.check(used).unwrap();
        }
        let error = watch.check(Some(101 * MIB)).unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::ResourceRefused)
        );
        assert!(
            error.to_string().contains("101 MB of the 100 MB"),
            "{error}"
        );
    }

    struct Fixture {
        root: tempfile::TempDir,
        resources: ExecutionResources,
        plan: RunPlan,
        bounds: StreamingBounds,
    }

    impl Fixture {
        fn new(reads: &[&str], threads: usize, fragments: u64) -> Result<Self> {
            let root = tempfile::tempdir()?;
            let fence = Fence::never();
            let (reference, _) = test_reference(root.path())?;
            let (layout, files) = fixture_mates(root.path(), "fastq", reads)?;
            let inputs = FastqInputs::capture(
                layout,
                &files,
                FastqLimits {
                    max_line_bytes: 3 * MIB as usize,
                    max_decoded_bytes: None,
                },
                &fence,
            )?;
            let paired = inputs.paired();
            let bounds = StreamingBounds {
                max_mate_record_bytes: [4096, if paired { 4096 } else { 0 }],
                decoded_bytes: if paired {
                    inputs.mate_decoded_bytes_upper().map(Some)
                } else {
                    [None; 2]
                },
                ..StreamingBounds::typical(paired, fragments)
            };
            let plan = RunPlan {
                cache_allocation: kallistors::pseudoalign::MatchCacheSize::from_bytes(8 * MIB)?
                    .allocation(threads)?,
                inputs,
                index_plan: QuantIndexPlan::inspect(&reference, false, &fence)?,
                assumed_pairs: None,
            };
            let resources = test_context(root.path(), "streaming", 512)?;
            Ok(Self {
                root,
                resources,
                plan,
                bounds,
            })
        }

        fn estimate(&self, bounds: StreamingBounds) -> Result<QuantResources> {
            let cache = self.plan.cache_allocation;
            QuantResources::streaming_estimate(
                &self.plan.index_plan,
                &self.plan.inputs,
                cache.workers(),
                cache.total_bytes() as u64,
                bounds,
            )
        }

        fn reserve(&self) -> Result<(ResourceReservation, QuantResources)> {
            let estimate = self.estimate(self.bounds)?;
            let guard = self.resources.reserve(
                "run",
                estimate.run_request(self.root.path()),
                &Fence::never(),
            )?;
            Ok((guard, estimate))
        }

        fn admission<'a>(
            &'a self,
            reservation: &'a mut ResourceReservation,
            estimate: QuantResources,
            fence: &'a Fence<'a>,
        ) -> Admission<'a> {
            Admission {
                plan: &self.plan,
                capacity: self.resources.limits().memory_bytes,
                timeout: self.resources.timeout(),
                bounds: self.bounds,
                retry: None,
                release_scratch: true,
                last_release: [None; 2],
                estimate,
                reservation,
                fence,
            }
        }

        fn with_reader<T>(
            &self,
            admission: &Mutex<Admission<'_>>,
            release_scratch: bool,
            fence: &Fence<'_>,
            run: impl FnOnce(CheckedFastq<'_>) -> Result<T>,
        ) -> Result<T> {
            with_stream_admission(admission, fence, |grow, release| {
                let mut budget = DecodeBudget::new(None);
                if release_scratch {
                    budget = budget.with_scratch_release(release);
                }
                run(
                    CheckedFastq::new(&self.plan.inputs, 0, self.bounds, &budget, fence)
                        .with_shape_admission(
                            crate::fastq::mapper_batch_records(false),
                            Some(grow),
                        ),
                )
            })
        }
    }

    #[test]
    fn paired_quantification_grows_while_its_mate_is_active_and_disk_is_held() -> Result<()> {
        let fence = Fence::never();
        let first = format!("@read {}\nACGT\n+\nIIII\n", "x".repeat(2 * MIB as usize));
        let second = "@read\nACGT\n+\nIIII\n";
        let fixture = Fixture::new(&[&first, second], 2, 1)?;
        let (mut reservation, estimate) = fixture.reserve()?;
        let before = reservation.snapshot().requested.clone();
        let resources = &fixture.resources;
        let disk_peer = crate::test_resources::hold_disk_headroom(
            resources.pool(),
            resources.limits(),
            crate::test_resources::owner(fixture.root.path(), "disk-peer", "fixture", None),
            ResourceRequest::compute(0, 1),
        )?;
        let summary = FastqSummary {
            paired: true,
            fragments: 1,
            decoded_bytes: first.len() as u64,
            max_record_bytes: first.len() as u64,
            min_sequence_bytes: 4,
            max_sequence_bytes: 4,
            ..Default::default()
        };
        let mut admission = fixture.admission(&mut reservation, estimate, &fence);
        // The live mate has not reached a refill boundary, so growing must
        // use the current reservation without waiting or reclaiming its buffers.
        assert!(admission.grow(0, &summary, 4, None, false)?);
        assert!(
            admission
                .bounds
                .covers(0, &summary, summary.max_record_bytes, 4)
        );
        assert!(admission.retry.is_none());
        let after = &admission.reservation.snapshot().requested;
        assert_eq!(after.disks, before.disks);
        assert_eq!(after.cpu_threads, before.cpu_threads);
        assert!(after.memory_bytes > before.memory_bytes);
        disk_peer.release()?;
        Ok(())
    }

    #[test]
    fn consumed_large_record_releases_memory_to_a_waiting_run_during_the_same_decode() -> Result<()>
    {
        use std::io::{BufRead, Read};

        let fence = Fence::never();
        let first_record = format!("@early {}\nACGT\n+\nIIII\n", "H".repeat(2 * MIB as usize));
        let tail = "@later\nACGT\n+\nIIII\n";
        let fixture = Fixture::new(&[&format!("{first_record}{tail}")], 1, 2)?;
        let resources = &fixture.resources;
        let capacity = resources.limits().memory_bytes;
        let (mut guard, estimate) = fixture.reserve()?;
        let admission = Mutex::new(fixture.admission(&mut guard, estimate, &fence));
        fixture.with_reader(&admission, true, &fence, |mut reader| {
            assert_eq!(reader.fill_buf()?, first_record.as_bytes());
            reader.consume(first_record.len());
            let occupied = admission.lock().unwrap().estimate.run_memory_bytes;
            let competing = capacity - occupied;
            let mut peer =
                resources.reserve("peer", ResourceRequest::compute(0, competing), &fence)?;
            let request = ResourceRequest::compute(0, competing + 4 * MIB);
            assert_eq!(
                peer.try_resize(request.clone())?.unwrap().resource,
                "memory"
            );

            assert_eq!(reader.fill_buf()?, tail.as_bytes());
            assert!(peer.try_resize(request)?.is_none());
            let mut decoded = String::new();
            reader.read_to_string(&mut decoded)?;
            assert_eq!(decoded, tail);
            let (_, summary) = reader
                .finish_engine(None, Ok(()))?
                .context("the decoder must remain open through the second record")?;
            assert_eq!(summary.fragments, 2);
            assert_eq!(summary.max_record_bytes, first_record.len() as u64);
            drop(peer);
            assert_eq!(resources.pool().snapshot()?.reservations.len(), 1);
            Ok(())
        })
    }

    #[test]
    fn late_fastq_growth_yields_cpu_and_waits_for_it_without_reopening_the_decoder() -> Result<()> {
        use rnaa_runtime::test_wait;
        use std::sync::mpsc;

        let fence = Fence::never();
        let text = format!(
            "@early\nACGT\n+\nIIII\n@late {}\nACGT\n+\nIIII\n",
            "H".repeat(MIB as usize)
        );
        let mut fixture = Fixture::new(&[&text], 1, 2)?;
        fixture.bounds.max_mate_record_bytes[0] = MIB / 2;
        let resources = &fixture.resources;
        let (mut reservation, estimate) = fixture.reserve()?;
        let capacity = resources.limits().memory_bytes;
        let bytes = capacity - estimate.run_memory_bytes;
        let mut blocker =
            Some(resources.reserve("other", ResourceRequest::compute(0, bytes), &fence)?);
        let timeout = resources.timeout();
        let cpu_threads = resources.limits().cpu_threads;
        let (signal, observed) = mpsc::channel();
        let mut signal = Some(signal);
        test_wait::observe_while("waiting to grow live input memory", move || {
            let mut blocker = blocker.take().unwrap();
            assert!(
                blocker
                    .try_resize(ResourceRequest::compute(cpu_threads, bytes + MIB / 4))
                    .unwrap()
                    .is_none()
            );
            assert!(
                blocker
                    .try_grow_memory(
                        ResourceRequest::compute(cpu_threads, capacity),
                        timeout,
                        &Fence::never(),
                        0,
                    )
                    .unwrap()
                    .is_some()
            );
            let mut blocker = Some(blocker);
            let signal = signal.take().unwrap();
            test_wait::observe_while("waiting to reacquire reader CPU", move || {
                drop(blocker.take());
                signal.send(()).unwrap();
                false
            });
            false
        });
        let admission = Mutex::new(fixture.admission(&mut reservation, estimate, &fence));
        let mut decoded = String::new();
        let (_, summary) = fixture.with_reader(&admission, false, &fence, |mut reader| {
            let consumed = reader.read_to_string(&mut decoded);
            reader
                .finish_engine(None, consumed.map_err(Into::into))?
                .context("growth contention interrupted the FASTQ decoder")
        })?;
        assert_eq!(decoded, text);
        assert_eq!(summary.fragments, 2);
        observed
            .try_recv()
            .context("growth must wait on the peer's CPU claim")?;
        assert_eq!(
            admission
                .lock()
                .unwrap()
                .reservation
                .snapshot()
                .requested
                .cpu_threads,
            1
        );
        assert_eq!(resources.pool().snapshot()?.reservations.len(), 1);
        Ok(())
    }

    #[test]
    fn waiting_for_mate_growth_returns_consumed_and_pending_copy_scratch() -> Result<()> {
        assert_wait_releases_memory(false)
    }

    #[test]
    fn serial_growth_returns_speculative_mapping_memory_before_waiting() -> Result<()> {
        assert_wait_releases_memory(true)
    }

    fn assert_wait_releases_memory(serial: bool) -> Result<()> {
        let reads = [2, 3].map(|length| {
            format!(
                "@read {}\nACGT\n+\nIIII\n",
                "H".repeat(length * MIB as usize - 1024)
            )
        });
        let mut fixture = Fixture::new(
            &reads.each_ref().map(String::as_str),
            if serial { 1 } else { 2 },
            1,
        )?;
        fixture.bounds.max_mate_record_bytes[0] = 2 * MIB;
        if serial {
            fixture.bounds.max_mate_sequence_bytes = [64 * 1024, 4];
        } else {
            fixture.bounds.max_mate_record_bytes[1] = MIB;
        }
        let (mut guard, estimate) = fixture.reserve()?;
        let initial_bytes = estimate.run_memory_bytes;
        let mut pending = StreamingBounds {
            max_mate_record_bytes: [4096, 3 * MIB],
            ..fixture.bounds
        };
        if serial {
            pending.max_mate_record_bytes[0] = 2 * MIB;
            pending.max_mate_sequence_bytes = [4, 128 * 1024];
        }
        assert!(fixture.estimate(pending)?.run_memory_bytes > initial_bytes);
        let resources = &fixture.resources;
        let bytes = resources.limits().memory_bytes - initial_bytes;
        let threads = estimate.threads as u64;
        let extra = if serial {
            4 * MIB
        } else {
            let fence = Fence::never();
            let admitted = fixture.admission(&mut guard, estimate.clone(), &fence);
            let retained = fixture.estimate(admitted.waiting_bounds(pending))?;
            let consumed = initial_bytes - retained.run_memory_bytes;
            assert!(consumed > 0);
            // Require both the consumed scratch and some of the paused mate's
            // copy allowance while retaining the two active mapper slots.
            consumed + MIB / 2
        };
        let request = ResourceRequest::compute(0, bytes + extra);
        let mut peer =
            resources.reserve("peer", ResourceRequest::compute(0, bytes), &Fence::never())?;
        assert_eq!(
            peer.try_resize(request.clone())?.unwrap().resource,
            "memory"
        );
        let peer = Mutex::new(Some(peer));
        let probe = || {
            let mut peer = peer.lock().unwrap();
            if let Some(held) = &mut *peer
                && held.try_resize(request.clone())?.is_none()
            {
                drop(peer.take());
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        let mut admission = fixture.admission(&mut guard, estimate, &fence);
        assert!(admission.wait_for_growth(1, pending)?);
        assert!(admission.bounds == pending);
        assert_eq!(
            admission.reservation.snapshot().requested.memory_bytes,
            fixture.estimate(pending)?.run_memory_bytes
        );
        assert_eq!(
            admission.reservation.snapshot().requested.cpu_threads,
            threads
        );
        assert!(peer.into_inner().unwrap().is_none());
        Ok(())
    }

    #[test]
    fn paired_prefixes_that_already_exceed_capacity_refuse_without_a_scan() -> Result<()> {
        let fence = Fence::never();
        let record_bytes = 2 * MIB;
        let header = "H".repeat(record_bytes as usize);
        let reads = [1, 2].map(|mate| format!("@read/{mate} {header}\nACGT\n+\nIIII\n"));
        let fixture = Fixture::new(&reads.each_ref().map(String::as_str), 2, 1)?;
        let (mut reservation, estimate) = fixture.reserve()?;
        let capacity = estimate.index_resident_bytes + estimate.run_memory_bytes + 4 * MIB;
        let mut admission = fixture.admission(&mut reservation, estimate, &fence);
        admission.capacity = capacity;
        let seen = FastqSummary {
            paired: true,
            max_record_bytes: record_bytes,
            min_sequence_bytes: 64,
            ..Default::default()
        };
        let error = admission
            .grow(0, &seen, 0, None, false)
            .err()
            .context("impossible paired prefix must fail before sizing")?;
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));

        let smallest_complete_pair = StreamingBounds {
            max_mate_record_bytes: [seen.max_record_bytes, 7],
            max_mate_sequence_bytes: [1; 2],
            max_mate_packed_bytes: [1; 2],
            min_mate_sequence_bytes: [usize::MAX; 2],
            ..fixture.bounds
        };
        let estimate = fixture.estimate(smallest_complete_pair)?;
        admission.capacity = estimate.index_resident_bytes + estimate.run_memory_bytes;
        assert!(!admission.grow(0, &seen, 0, None, false)?);
        admission.capacity += MIB;
        assert!(admission.grow(0, &seen, 0, None, false)?);
        let other = MateObservation {
            summary: seen.clone(),
            finished: false,
        };
        let error = admission
            .grow(1, &seen, 0, Some(&other), false)
            .err()
            .context("both prefixes exceed capacity")?;
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));

        let finished = MateObservation {
            summary: FastqSummary {
                fragments: 1,
                max_record_bytes: seen.max_record_bytes / 2,
                max_sequence_bytes: 4,
                min_sequence_bytes: 4,
                max_mate_packed_bytes: [4, 0],
                ..seen.clone()
            },
            finished: true,
        };
        let mut actual = smallest_complete_pair;
        observe_mate(&mut actual, 0, &finished.summary);
        observe_mate(&mut actual, 1, &seen);
        let estimate = fixture.estimate(actual)?;
        admission.capacity = estimate.index_resident_bytes + estimate.run_memory_bytes;
        assert!(admission.grow(1, &seen, 0, Some(&finished), false)?);
        assert_eq!(
            admission.bounds.max_mate_record_bytes,
            actual.max_mate_record_bytes
        );
        Ok(())
    }
}
