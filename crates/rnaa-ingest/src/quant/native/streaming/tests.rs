use super::*;
use crate::{
    fastq::{FastqLimits, fixture_mates},
    quant::index_group::{test_context, test_reference},
};
use rnaa_storage::{error::FailureClass, resources::ResourceRequest};

const MIB: u64 = 1024 * 1024;

#[test]
fn watched_mapping_stops_only_at_the_declared_memory() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources_for(root.path(), 100)?;
    let watch = MemoryWatch::new(&resources);
    for used in [None, Some(0), Some(100 * MIB)] {
        watch.check(|| used)?;
    }
    // What the process gives back is enough.
    let used = std::cell::Cell::new(101);
    watch.check(|| Some(used.replace(90) * MIB))?;

    let failure = |error: &anyhow::Error| rnaa_storage::error::Failure::of(error).class;
    let paths = rnaa_storage::ProjectPaths::new(root.path());
    memory_turn::begin(&paths);
    let error = watch.check(|| Some(101 * MIB)).unwrap_err();
    assert!(
        error.to_string().contains("101 MB of the 100 MB"),
        "{error}"
    );
    assert_eq!(failure(&error), FailureClass::Temporary);
    assert_eq!(memory_turn::end(&paths)?.run, "RUN");
    // Alone in a fresh command, it is the run that needs the memory.
    memory_turn::begin(&paths);
    let error = watch.check(|| Some(101 * MIB)).unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::ResourceRefused)
    );
    assert_eq!(failure(&error), FailureClass::NeedsResources);
    assert!(!memory_turn::is_over(root.path()));
    Ok(())
}

fn resources_for(root: &std::path::Path, memory_mb: u64) -> Result<ExecutionResources> {
    let config = rnaa_storage::resources::ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        memory_mb,
        ..Default::default()
    };
    let owner = rnaa_storage::resources::ReservationOwner::new(
        root.canonicalize()?,
        "quant",
        "attempt",
        Some("RUN"),
    );
    ExecutionResources::open(&config, owner)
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
            live: false,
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
                    .with_shape_admission(crate::fastq::mapper_batch_records(false), Some(grow)),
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
fn consumed_large_record_releases_memory_to_a_waiting_run_during_the_same_decode() -> Result<()> {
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
        let mut peer = resources.reserve("peer", ResourceRequest::compute(0, competing), &fence)?;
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
    let mut blocker = Some(crate::test_resources::another_command(
        resources,
        ResourceRequest::compute(0, bytes),
    )?);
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
