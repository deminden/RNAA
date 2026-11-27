use super::*;
use crate::fastq::{FastqInputs, StreamingBounds};
use crate::quant::resources::QuantResources;
use crate::test_resources;
use rnaa_storage::resources::{ExecutionResources, ResourceRequest};
use std::{
    sync::{atomic::AtomicBool, mpsc},
    time::Duration,
};
const MIB: u64 = 1024 * 1024;
pub(in crate::quant) fn context(
    root: &Path,
    label: &str,
    memory: u64,
) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &test_resources::config(root, 2, memory, 10),
        test_resources::owner(root.join(label), "quant", label, Some("RUN")),
    )
}
pub(super) fn estimate(
    root: &Path,
    reference: &ReferenceBundle,
    group: &QuantIndexGroup,
    sequence: &str,
) -> Result<QuantResources> {
    let files = inputs(root, sequence, false)?;
    let sources = FastqInputs::fixture(LibraryLayout::Single, &files)?;
    let summary = sources.inspect(&Fence::never())?;
    QuantResources::streaming_estimate(
        &group.preflight(reference, &Fence::never())?,
        &sources,
        1,
        MIB,
        StreamingBounds::from_observed(&summary),
    )
}

#[test]
fn shared_graph_and_process_allowance_are_charged_once_until_eviction() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let group = group(&reference)?;
    let estimate = estimate(root.path(), &reference, &group, &sequence)?;
    let graph = group
        .preflight(&reference, &Fence::never())?
        .resident_estimate_bytes;
    assert_eq!(
        u128::from(estimate.index_resident_bytes - graph),
        crate::quant::PROCESS_MEMORY_BYTES
    );
    let context = context(root.path(), "owner", 512)?;
    let request = estimate.run_request(root.path());
    let first = group.acquire(
        &reference,
        &estimate,
        request.clone(),
        &context,
        &Fence::never(),
    )?;
    let weak = Arc::downgrade(&first.index);
    assert_eq!(
        group.stream_memory_hint(&context, 1)?,
        Some(context.limits().memory_bytes - request.memory_bytes)
    );
    let second = group.acquire(&reference, &estimate, request, &context, &Fence::never())?;
    assert_eq!(group.stream_memory_hint(&context, 1)?, None);
    assert!(Arc::ptr_eq(&first.index, &second.index));
    assert_eq!(context.pool().snapshot()?.reservations.len(), 3);
    assert_eq!(
        context.pool().snapshot()?.memory_bytes,
        estimate.index_resident_bytes + 2 * estimate.run_memory_bytes
    );
    assert!(!group.release_idle()?);
    assert_eq!(group.stats().successful_loads, 1);
    drop(first);
    assert_eq!(context.pool().snapshot()?.reservations.len(), 2);
    assert!(!group.release_idle()?);
    drop(second);
    assert_eq!(context.pool().snapshot()?.reservations.len(), 1);
    assert!(weak.upgrade().is_some());
    assert!(group.release_idle()?);
    assert!(weak.upgrade().is_none());
    assert!(context.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn memory_hint_uses_competing_claim_when_requested_cpus_are_available() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, _) = reference(root.path())?;
    let group = group(&reference)?;
    let mapper = context(root.path(), "mapper", 512)?;
    let peer = context(root.path(), "peer", 384)?;
    let _claim = peer.reserve(
        "work",
        ResourceRequest::compute(1, 200 * MIB),
        &Fence::never(),
    )?;
    assert_eq!(group.stream_memory_hint(&mapper, 1)?, Some(184 * MIB));
    assert_eq!(group.stream_memory_hint(&mapper, 2)?, None);
    Ok(())
}

#[test]
fn idle_graph_is_evicted_before_waiting_for_run_capacity() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let a = group(&reference)?;
    let b = group(&reference)?;
    let estimate = estimate(root.path(), &reference, &a, &sequence)?;
    let context_a = context(root.path(), "a", 256)?;
    let context_b = context(root.path(), "b", 256)?;
    let request = estimate.run_request(root.path());
    let first = a.acquire(
        &reference,
        &estimate,
        request.clone(),
        &context_a,
        &Fence::never(),
    )?;
    let weak = Arc::downgrade(&first.index);
    drop(first);
    drop(b.acquire(
        &reference,
        &estimate,
        request.clone(),
        &context_b,
        &Fence::never(),
    )?);
    let blocker = context_b.reserve(
        "blocker",
        ResourceRequest::compute(
            0,
            context_a.limits().memory_bytes
                - 2 * estimate.index_resident_bytes
                - request.memory_bytes
                + 1,
        ),
        &rnaa_storage::Fence::never(),
    )?;
    let (tx, rx) = mpsc::channel();
    let notified = AtomicBool::new(false);
    let cancelled = AtomicBool::new(false);
    std::thread::scope(|scope| -> Result<()> {
        let worker = scope.spawn(|| {
            let probe = || {
                if cancelled.load(Ordering::SeqCst) {
                    bail!("cancelled wait");
                }
                if a.stats().evictions > 0 && !notified.swap(true, Ordering::SeqCst) {
                    tx.send(())?;
                }
                Ok(())
            };
            a.acquire(
                &reference,
                &estimate,
                request,
                &context_a,
                &Fence::with_interval(&probe, Duration::ZERO),
            )
        });
        let observed = rx.recv_timeout(Duration::from_secs(5));
        if observed.is_err() {
            cancelled.store(true, Ordering::SeqCst);
            drop(blocker);
            let _ = worker.join();
            observed?;
            unreachable!();
        }
        assert!(weak.upgrade().is_none());
        assert_eq!(context_a.pool().snapshot()?.reservations.len(), 2);
        drop(blocker);
        let run = worker.join().unwrap()?;
        assert_eq!(a.stats().successful_loads, 2);
        drop(run);
        Ok(())
    })?;
    a.release_idle()?;
    b.release_idle()?;
    assert!(context_a.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn preflight_wait_can_release_the_same_groups_idle_index() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let group = group(&reference)?;
    let estimate = estimate(root.path(), &reference, &group, &sequence)?;
    let context = context(root.path(), "owner", 256)?;
    let run = group.acquire(
        &reference,
        &estimate,
        estimate.run_request(root.path()),
        &context,
        &Fence::never(),
    )?;
    let weak = Arc::downgrade(&run.index);
    drop(run);
    let request = crate::fastq::capture_request(&[])?;
    let resident = context.pool().snapshot()?.memory_bytes;
    let warm = request.memory_bytes - crate::fastq::CAPTURE_PROCESS_BYTES;
    let scan = group.acquire_scan(&context, request.clone(), &Fence::never())?;
    assert!(context.pool().snapshot()?.memory_bytes >= resident + warm);
    assert!(!group.release_idle()?);
    drop(scan);
    let blocker = context.reserve(
        "blocker",
        ResourceRequest::compute(0, context.limits().memory_bytes - resident - warm + 1),
        &rnaa_storage::Fence::never(),
    )?;
    let scan = group.acquire_scan(&context, request, &Fence::never())?;
    assert!(weak.upgrade().is_none());
    let snapshot = context.pool().snapshot()?;
    assert_eq!(snapshot.reservations.len(), 2);
    assert_eq!(
        snapshot.memory_bytes,
        context.limits().memory_bytes - resident + crate::fastq::CAPTURE_PROCESS_BYTES + 1
    );
    drop(scan);
    drop(blocker);
    assert!(context.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancellation_before_or_after_load_releases_both_bundled_claims() -> Result<()> {
    for after_load in [false, true] {
        let root = tempfile::tempdir()?;
        let (reference, sequence) = reference(root.path())?;
        let group = group(&reference)?;
        let estimate = estimate(root.path(), &reference, &group, &sequence)?;
        let context = context(root.path(), "owner", 256)?;
        let probe = || {
            if context.pool().snapshot()?.reservations.len() == 2
                && (!after_load || group.attempts.load(Ordering::SeqCst) > 0)
            {
                bail!("cancelled bundled load");
            }
            Ok(())
        };
        let result = group.acquire(
            &reference,
            &estimate,
            estimate.run_request(root.path()),
            &context,
            &Fence::with_interval(&probe, Duration::ZERO),
        );
        assert!(result.is_err());
        assert!(context.pool().snapshot()?.reservations.is_empty());
        assert_eq!(group.stats().load_attempts, usize::from(after_load));
        assert_eq!(group.stats().successful_loads, 0);
        assert!(!group.release_idle()?);
    }
    Ok(())
}

#[test]
fn admitted_paired_mapping_matches_the_present_engine_and_releases_run_memory() -> Result<()> {
    if test_resources::ran_in_own_process(
        module_path!(),
        "admitted_paired_mapping_matches_the_present_engine_and_releases_run_memory",
    )? {
        return Ok(());
    }
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let files = inputs(root.path(), &sequence, true)?;
    let mut config = test_config(root.path());
    config.resources.memory_mb = 512;
    config.quant.threads = 2;
    let attempt = QuantAttempt::prepare(
        &root.path().join("admitted"),
        "PAIRED",
        LibraryLayout::Paired,
        &config,
    )?;
    let group = group(&reference)?;
    let actual = attempt.quantify(&group, &reference, &files, &config, &Fence::never())?;
    let context = &attempt.resources;
    let manifest: serde_json::Value = serde_json::from_slice(&fs::read(actual.manifest_path)?)?;
    assert_eq!(
        manifest["parameters"]["resource_execution"]["reservations"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(context.pool().snapshot()?.reservations.len(), 1);
    assert_eq!(context.pool().snapshot()?.cpu_threads, 0);

    config.resources.memory_mb = 160;
    config.quant.threads = 1;
    let smaller = QuantAttempt::prepare(
        &root.path().join("resident"),
        "PAIRED",
        LibraryLayout::Paired,
        &config,
    )?;
    let resident = smaller.quantify(&group, &reference, &files, &config, &Fence::never())?;
    let manifest: serde_json::Value = serde_json::from_slice(&fs::read(resident.manifest_path)?)?;
    assert_eq!(
        manifest["parameters"]["resource_execution"]["estimate"]["model"],
        "kallistors-streaming-mapping-em-v2"
    );
    assert_eq!(group.stats().successful_loads, 1);
    assert_eq!(
        fs::read(&actual.abundance_h5)?,
        fs::read(resident.out_dir.join("abundance.h5"))?
    );
    group.release_idle()?;
    assert!(context.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
