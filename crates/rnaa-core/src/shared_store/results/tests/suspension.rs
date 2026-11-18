//! Source proof must not fragment memory while different requests await copying.
use super::*;
use crate::resources::{ResourceConfig, ResourceRequest};
use std::sync::{Arc, Barrier};

#[test]
fn source_verification_waits_for_cpu_without_retaining_a_metadata_prefix() -> Result<()> {
    use crate::resources::Admission;
    use std::sync::atomic::{AtomicUsize, Ordering};
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    store.register_result(&source, &publish(&source, "first")?)?;
    let mut lease =
        JobLease::try_acquire(&consumer, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    let resources = execution(root.path(), lease.attempt_id(), "pool")?;
    let held = match resources.try_reserve(
        "blocker",
        ResourceRequest {
            cpu_threads: 1,
            ..Default::default()
        },
    )? {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected CPU blocker wait"),
    };
    let pool = resources.pool().clone();
    let claim = store.claim_result(OutputGroup::De, &request("first"), &owned, Duration::ZERO)?;
    let checks = Arc::new(AtomicUsize::new(0));
    let count = checks.clone();
    let worker = std::thread::spawn(move || {
        claim.find_checked(&owned, &resources, &|_| Ok(true), &|| {
            count.fetch_add(1, Ordering::SeqCst);
            Ok(())
        })
    });
    let start = std::time::Instant::now();
    while checks.load(Ordering::SeqCst) < 3 {
        assert!(
            !worker.is_finished(),
            "source inspection exited before admission wait"
        );
        assert!(start.elapsed() < Duration::from_secs(5));
        rnaa_runtime::test_wait::poll();
    }
    let usage = pool.snapshot()?;
    assert_eq!(usage.reservations.len(), 1);
    assert_eq!(usage.cpu_threads, 1);
    assert_eq!(
        usage.memory_bytes, 0,
        "only the external CPU blocker may remain"
    );
    assert!(consumer.cancel_job(lease.attempt_id())?);
    assert!(worker.join().unwrap().is_err());
    drop(held);
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(
        !source
            .generation_gc(GenerationGcOptions {
                apply: false,
                purge_expired: false,
                trash_days: 7
            })?
            .busy
    );
    lease.finish(JobOutcome::Interrupted, None)?;
    Ok(())
}

#[test]
fn owned_validation_cannot_substitute_a_different_source_or_consumer() -> Result<()> {
    use std::cell::RefCell;
    let root = tempfile::tempdir()?;
    let first = project(&root.path().join("first"))?;
    let second = project(&root.path().join("second"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    store.register_result(&first, &publish(&first, "first")?)?;
    store.register_result(&second, &publish(&second, "first")?)?;
    let resources = execution(root.path(), "validation", "pool")?;
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &consumer,
        Duration::ZERO,
    )?;
    // Excluding the second project's own catalog yields the older source with a
    // different consumer. Ordinary discovery below first inspects the newer one.
    let different = RefCell::new(Some(claim.find(&second, &resources)?.unwrap()));
    let selected = claim.find_mapped(
        &consumer,
        &resources,
        &|source| {
            drop(source);
            Ok(different.borrow_mut().take())
        },
        &|| Ok(()),
    )?;
    assert!(
        selected.is_none(),
        "a mapper must return its own reconstructed proof"
    );
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
fn execution(root: &Path, attempt: &str, pool: &str) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.join(pool).display().to_string(),
            cpu_threads: 1,
            memory_mb: 255,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: root.into(),
            attempt_id: attempt.into(),
            stage: "test.shared".into(),
            run_accession: None,
        },
    )
}
fn work() -> ResourceRequest {
    ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 160 * 1024 * 1024,
        ..Default::default()
    }
}

#[test]
fn active_shared_proofs_recheck_the_scientific_request_catalog() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    let resources = execution(root.path(), "validation", "pool")?;
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &consumer,
        Duration::ZERO,
    )?;
    let result = claim.find(&consumer, &resources)?.unwrap();
    result.verify_current()?;
    // Keep bytes, stage, ID, inventory and files unchanged. A bad canonical
    // request row must still fence an already-held foreign source proof.
    Connection::open(source.path())?.execute(
        "UPDATE scientific_requests SET request_json=replace(request_json,'first','other') WHERE request_sha256=?1",
        [&head.request_sha256],
    )?;
    assert!(
        result.verify_current().is_err(),
        "catalog corruption after lookup cannot remain current"
    );
    Ok(())
}
#[test]
fn different_source_requests_release_metadata_then_admit_complete_copy_bundles() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let a = project(&root.path().join("a"))?;
    let b = project(&root.path().join("b"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let first = publish(&source, "first")?;
    store.register_result(&source, &first)?;
    store.register_result(&source, &publish(&source, "second")?)?;
    let ra = execution(root.path(), "a", "pool")?;
    let rb = execution(root.path(), "b", "pool")?;
    let qa = store.claim_result(OutputGroup::De, &request("first"), &a, Duration::ZERO)?;
    let qb = store.claim_result(OutputGroup::De, &request("second"), &b, Duration::ZERO)?;
    let ar = qa.find(&a, &ra)?.unwrap();
    let br = qb.find(&b, &rb)?.unwrap();
    let memory = ar.retained_memory_bytes() + br.retained_memory_bytes();
    assert!(ar.retained_memory_bytes() + work().memory_bytes <= ra.limits().memory_bytes);
    assert!(br.retained_memory_bytes() + work().memory_bytes <= ra.limits().memory_bytes);
    assert!(
        memory + work().memory_bytes > ra.limits().memory_bytes,
        "this fixture must expose retained-reader hold-and-wait"
    );
    let at = ar.suspend()?;
    let bt = br.suspend()?;
    assert!(ra.pool().snapshot()?.reservations.is_empty());
    assert!(
        source
            .generation_gc(GenerationGcOptions {
                apply: false,
                purge_expired: false,
                trash_days: 7
            })?
            .busy,
        "maintenance stays excluded even with no decoded proof or memory claim"
    );
    let pool = ra.pool().clone();
    let barrier = Arc::new(Barrier::new(3));
    let run = |token: crate::shared_store::SuspendedSharedResult,
               resources: ExecutionResources,
               target: PathBuf,
               ready: Arc<Barrier>| {
        std::thread::spawn(move || -> Result<()> {
            ready.wait();
            let mut guards = resources
                .reserve_bundle(
                    vec![("source", token.metadata_request()), ("copy", work())],
                    &|| Ok(()),
                )?
                .into_iter();
            let metadata = guards.next().unwrap();
            let _work = guards.next().unwrap();
            let result = token.resume(metadata)?;
            result.copy(ArtifactKind::Counts, &target)?;
            result.verify_current()?;
            Ok(())
        })
    };
    let ta = run(at, ra, root.path().join("a/copy.tsv"), barrier.clone());
    let tb = run(bt, rb, root.path().join("b/copy.tsv"), barrier.clone());
    barrier.wait();
    ta.join().unwrap()?;
    tb.join().unwrap()?;
    assert_eq!(fs::read(root.path().join("a/copy.tsv"))?, b"first");
    assert_eq!(fs::read(root.path().join("b/copy.tsv"))?, b"second");
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(
        !source
            .generation_gc(GenerationGcOptions {
                apply: false,
                purge_expired: false,
                trash_days: 7
            })?
            .busy
    );
    Ok(())
}
#[test]
fn suspended_sources_revalidate_capacity_owner_pool_cancellation_and_source_evidence() -> Result<()>
{
    for mode in [
        "allowance",
        "owner",
        "pool",
        "cancel",
        "payload",
        "request",
        "growth",
    ] {
        let root = tempfile::tempdir()?;
        let source = project(&root.path().join("source"))?;
        let consumer = project(&root.path().join("consumer"))?;
        let store = SharedStore::open(&root.path().join("shared"))?;
        let head = publish(&source, "first")?;
        store.register_result(&source, &head)?;
        let mut lease =
            JobLease::try_acquire(&consumer, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
        let owned = lease.database();
        let resources = execution(root.path(), lease.attempt_id(), "pool")?;
        let claim =
            store.claim_result(OutputGroup::De, &request("first"), &owned, Duration::ZERO)?;
        let token = claim.find(&owned, &resources)?.unwrap().suspend()?;
        assert_eq!(token.head(), &head);
        assert!(resources.pool().snapshot()?.reservations.is_empty());
        let mut needed = token.metadata_request();
        let alternate = execution(
            root.path(),
            if mode == "owner" {
                "other"
            } else {
                lease.attempt_id()
            },
            if mode == "pool" { "other-pool" } else { "pool" },
        )?;
        match mode {
            "allowance" => needed.memory_bytes -= 1,
            "cancel" => {
                assert!(consumer.cancel_job(lease.attempt_id())?);
            }
            "payload" => fs::write(head.payload_path.join("counts.tsv"), b"other")?,
            "request" => {
                Connection::open(source.path())?.execute(
                "UPDATE scientific_requests SET request_json=replace(request_json,'first','other') WHERE request_sha256=?1",
                [&head.request_sha256])?;
            }
            "growth" => {
                publish(&source, "a new independent source generation")?;
            }
            _ => {}
        }
        let mut guards = alternate
            .reserve_bundle(vec![("source", needed), ("work", work())], &|| Ok(()))?
            .into_iter();
        let metadata = guards.next().unwrap();
        let work = guards.next().unwrap();
        let error = token.resume(metadata).err().expect(mode);
        if mode == "cancel" {
            assert!(format!("{error:#}").contains("cancelled"));
        } else if mode == "growth" {
            assert!(format!("{error:#}").contains("metadata grew"));
        }
        drop(work);
        assert!(
            resources.pool().snapshot()?.reservations.is_empty(),
            "{mode}"
        );
        assert!(
            alternate.pool().snapshot()?.reservations.is_empty(),
            "{mode}"
        );
        assert!(
            consumer
                .generation_head(OutputGroup::De, consumer.project_id())?
                .is_none(),
            "{mode}"
        );
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}
