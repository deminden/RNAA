//! Source proof must not fragment memory while different requests await copying.
use super::*;
use crate::error::{Condition, condition};
use crate::resources::ResourceRequest;
use std::cell::{Cell, RefCell};

#[test]
fn source_verification_waits_for_cpu_without_retaining_a_metadata_prefix() -> Result<()> {
    use crate::resources::Admission;
    use std::sync::mpsc;
    let (root, source, consumer, store, head) = published_pair()?;
    let mut lease = normalization_lease(&consumer)?;
    let owned = lease.database();
    let resources = execution(root.path(), lease.attempt_id(), "pool")?;
    let other = crate::resources::ResourcePool::open(resources.pool().root())?;
    let blocker = crate::resources::ReservationOwner::new(root.path(), "blocker", "other", None);
    let request_cpu = ResourceRequest::compute(1, 0);
    let held = match other.try_reserve(resources.limits(), blocker, request_cpu)? {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected CPU blocker wait"),
    };
    let pool = resources.pool().clone();
    let claim = claim_de(&store, &request("first"), &owned, Duration::ZERO)?;
    let source_path = source.path().to_owned();
    let source_project = source.project_id().to_owned();
    let (waited, wait_observed) = mpsc::channel();
    let (resume, release) = mpsc::channel();
    let worker = std::thread::spawn(move || {
        let reported = Cell::new(false);
        let probe = || owned.check_job_now();
        source::inspect(
            &claim,
            &owned,
            &resources,
            (&source_path, &source_project, &head.generation_id),
            0,
            &Fence::from_env(&probe),
            Some(&|wait| {
                assert_eq!(wait.resource, "CPU");
                if !reported.replace(true) {
                    waited.send(())?;
                    release.recv_timeout(Duration::from_secs(5))?;
                }
                Ok(())
            }),
        )
    });
    wait_observed.recv_timeout(Duration::from_secs(5))?;
    let usage = pool.snapshot()?;
    assert_eq!(usage.reservations.len(), 1);
    assert_eq!(usage.cpu_threads, 1);
    assert_eq!(
        usage.memory_bytes, 0,
        "only the external CPU blocker may remain"
    );
    assert!(consumer.cancel_job(lease.attempt_id())?);
    resume.send(())?;
    let error = worker
        .join()
        .unwrap()
        .err()
        .context("cancelled source inspection returned a result")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    drop(held);
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(!maintenance_busy(&source)?);
    lease.finish(JobOutcome::Interrupted, None)?;
    Ok(())
}

#[test]
fn owned_validation_cannot_substitute_a_different_source_or_consumer() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = project(&root.path().join("first"))?;
    let second = project(&root.path().join("second"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    store.register_result(&first, &publish(&first, "first")?)?;
    store.register_result(&second, &publish(&second, "first")?)?;
    let resources = execution(root.path(), "validation", "pool")?;
    let claim = claim_de(&store, &request("first"), &consumer, Duration::ZERO)?;
    // Excluding the second project's own catalog yields the older source with a
    // different consumer. Ordinary discovery below first inspects the newer one.
    let different = RefCell::new(Some(find_source(&claim, &second, &resources)?.unwrap()));
    let selected = claim.find(
        &consumer,
        &resources,
        0,
        &Fence::never(),
        |source| {
            drop(source);
            Ok(different.borrow_mut().take())
        },
        None,
    )?;
    assert!(
        selected.is_none(),
        "a mapper must return its own reconstructed proof"
    );
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
fn execution(root: &Path, attempt: &str, pool: &str) -> Result<ExecutionResources> {
    result_resources(root, attempt, pool, 255)
}
fn work() -> ResourceRequest {
    ResourceRequest::compute(1, 160 * 1024 * 1024)
}

#[test]
fn active_shared_proofs_recheck_the_scientific_request_catalog() -> Result<()> {
    let (root, source, consumer, store, head) = published_pair()?;
    let resources = execution(root.path(), "validation", "pool")?;
    let claim = claim_de(&store, &request("first"), &consumer, Duration::ZERO)?;
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    result.verify_current(&Fence::never())?;
    // Keep bytes, stage, ID, inventory and files unchanged. A bad canonical
    // request row must still fence an already-held foreign source proof.
    Connection::open(source.path())?.execute(
        "UPDATE scientific_requests SET request_json=replace(request_json,'first','other') WHERE request_sha256=?1",
        [&head.request_sha256],
    )?;
    assert!(
        result.verify_current(&Fence::never()).is_err(),
        "catalog corruption after lookup cannot remain current"
    );
    Ok(())
}

#[test]
fn unrelated_scientific_requests_do_not_expand_a_suspended_source_claim() -> Result<()> {
    let (root, source, consumer, store, head) = published_pair()?;
    let resources = execution(root.path(), "validation", "pool")?;
    let claim = claim_de(&store, &request("first"), &consumer, Duration::ZERO)?;
    let fence = Fence::never();
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    let held = result.suspend(&fence)?;

    // This request is present in the source catalog but is outside the
    // candidate's lookup and cannot be decoded by either verification pass.
    let unrelated = request(&"x".repeat(3 * 1024 * 1024));
    let digest = unrelated.digest()?;
    Connection::open(source.path())?.execute(
        "INSERT INTO scientific_requests VALUES (?1,?2,?3,?2,?4)",
        params![
            source.project_id(),
            digest,
            unrelated.stage,
            serde_json::to_string(&unrelated)?
        ],
    )?;
    let (resumed, work_claim) =
        held.resume_with_work(&resources, "source", ("work", work()), &fence, None)?;
    assert_eq!(resumed.head(), &head);
    resumed.verify_current(&fence)?;
    drop(resumed);
    drop(work_claim);
    let rediscovered = find_source(&claim, &consumer, &resources)?.unwrap();
    assert_eq!(rediscovered.head(), &head);
    assert!(rediscovered.retained_memory_bytes() < 80 * 1024 * 1024);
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
    let qa = claim_de(&store, &request("first"), &a, Duration::ZERO)?;
    let qb = claim_de(&store, &request("second"), &b, Duration::ZERO)?;
    let ar = find_source(&qa, &a, &ra)?.unwrap();
    let br = find_source(&qb, &b, &rb)?.unwrap();
    let memory = ar.retained_memory_bytes() + br.retained_memory_bytes();
    assert!(ar.retained_memory_bytes() + work().memory_bytes <= ra.limits().memory_bytes);
    assert!(br.retained_memory_bytes() + work().memory_bytes <= ra.limits().memory_bytes);
    assert!(
        memory + work().memory_bytes > ra.limits().memory_bytes,
        "this fixture must expose retained-reader hold-and-wait"
    );
    let at = ar.suspend(&Fence::never())?;
    let bt = br.suspend(&Fence::never())?;
    assert!(ra.pool().snapshot()?.reservations.is_empty());
    assert!(
        maintenance_busy(&source)?,
        "maintenance stays excluded even with no decoded proof or memory claim"
    );
    let pool = ra.pool().clone();
    let fence = &crate::Fence::never();
    let (first_result, first_work) =
        at.resume_with_work(&ra, "source", ("copy", work()), fence, None)?;
    first_result.copy(ArtifactKind::Counts, &root.path().join("a/copy.tsv"), fence)?;
    first_result.verify_current(fence)?;
    let held = RefCell::new(Some((first_result, first_work)));
    let (second_result, second_work) = bt.resume_with_work(
        &rb,
        "source",
        ("copy", work()),
        fence,
        Some(&|_| {
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                2,
                "blocked request retained a partial allowance"
            );
            drop(
                held.borrow_mut()
                    .take()
                    .context("second bundle waited after the first released")?,
            );
            Ok(())
        }),
    )?;
    assert!(
        held.into_inner().is_none(),
        "second bundle never observed first bundle's work claim"
    );
    second_result.copy(ArtifactKind::Counts, &root.path().join("b/copy.tsv"), fence)?;
    second_result.verify_current(fence)?;
    drop(second_result);
    drop(second_work);
    assert_eq!(fs::read(root.path().join("a/copy.tsv"))?, b"first");
    assert_eq!(fs::read(root.path().join("b/copy.tsv"))?, b"second");
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(!maintenance_busy(&source)?);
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
        let (root, source, consumer, store, head) = published_pair()?;
        let mut lease = normalization_lease(&consumer)?;
        let owned = lease.database();
        let resources = execution(root.path(), lease.attempt_id(), "pool")?;
        let claim = claim_de(&store, &request("first"), &owned, Duration::ZERO)?;
        let token = find_source(&claim, &owned, &resources)?
            .unwrap()
            .suspend(&Fence::never())?;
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
            "payload" => {
                let corrupted = head.payload_path.join("counts.tsv");
                crate::generations::make_payload_writable(&corrupted)?;
                fs::write(&corrupted, b"other")?;
            }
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
            .reserve_bundle(
                vec![("source", needed), ("work", work())],
                &crate::Fence::never(),
            )?
            .into_iter();
        let metadata = guards.next().unwrap();
        let work = guards.next().unwrap();
        let error = token.resume(metadata, &Fence::never()).err().expect(mode);
        if mode == "cancel" {
            assert_eq!(condition(&error), Some(Condition::Cancelled));
        } else if mode == "growth" {
            assert_eq!(condition(&error), Some(Condition::InputChanged));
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
