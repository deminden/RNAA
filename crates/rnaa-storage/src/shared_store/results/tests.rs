use super::*;
use crate::generations::{Generation, GenerationGcOptions, GenerationHead};
use crate::jobs::{JobLease, JobOutcome, lifecycle::Publication};
use crate::resources::{ExecutionResources, ReservationOwner};
use crate::test_support::create_project as project;
use crate::test_support::write_artifact;
use crate::{ArtifactKind, ArtifactRecord};
use serde_json::{Value, json};

fn claim_de(
    store: &SharedStore,
    request: &StageRequest<Value>,
    db: &Database,
    timeout: Duration,
) -> Result<SharedResultClaim> {
    store.claim_result_key(
        OutputGroup::De,
        &SharedResultKey::from_request(request)?,
        db,
        timeout,
        &Fence::never(),
        None,
    )
}

fn find_source(
    claim: &SharedResultClaim,
    db: &Database,
    resources: &ExecutionResources,
) -> Result<Option<SharedResult>> {
    claim.find(
        db,
        resources,
        0,
        &Fence::never(),
        |source| Ok(Some(source)),
        None,
    )
}

fn request(value: &str) -> StageRequest<Value> {
    StageRequest::new("normalize", 1, json!({"scientific_value":value}))
}
fn resources(root: &Path) -> Result<ExecutionResources> {
    result_resources(root, "inspection", "pool", 512)
}

fn result_resources(
    root: &Path,
    attempt: &str,
    pool: &str,
    memory_mb: u64,
) -> Result<ExecutionResources> {
    let config = crate::resources::ResourceConfig {
        pool_root: root.join(pool).display().to_string(),
        cpu_threads: 1,
        memory_mb,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    ExecutionResources::open(
        &config,
        ReservationOwner::new(root, "test.shared", attempt, None),
    )
}

fn normalization_lease(db: &Database) -> Result<JobLease> {
    JobLease::try_acquire(db, crate::jobs::JobStage::Normalize, None, &[])?
        .context("normalization fixture could not acquire its project lease")
}

fn begin_result(db: &Database, value: &str) -> Result<(JobLease, Generation)> {
    let lease = normalization_lease(db)?;
    let owned = lease.database();
    owned.set_job_request(&request(value).digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::De)?;
    Ok((lease, generation))
}

fn preparing(db: &Database, value: &str) -> Result<(JobLease, Generation, Vec<ArtifactRecord>)> {
    let (lease, generation) = begin_result(db, value)?;
    let file = generation.head().payload_path.join("counts.tsv");
    let record = write_artifact(db, ArtifactKind::Counts, &file, None, value)?;
    Ok((lease, generation, vec![record]))
}
fn publish(db: &Database, value: &str) -> Result<GenerationHead> {
    let (mut lease, mut generation, records) = preparing(db, value)?;
    let head = Publication::new(&mut generation, &request(value), &[]).commit(
        &records,
        &Fence::never(),
        |head| Ok(head.clone()),
        |_, _| Ok(()),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(head)
}

fn result_projects() -> Result<(tempfile::TempDir, Database, Database, SharedStore)> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    Ok((root, source, consumer, store))
}

fn published_pair() -> Result<(
    tempfile::TempDir,
    Database,
    Database,
    SharedStore,
    GenerationHead,
)> {
    let (root, source, consumer, store) = result_projects()?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    Ok((root, source, consumer, store, head))
}

fn maintenance_busy(db: &Database) -> Result<bool> {
    Ok(db
        .generation_gc(GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })?
        .busy)
}

#[test]
fn complete_source_is_pinned_read_only_and_consumed_bytes_are_verified() -> Result<()> {
    let (root, source, consumer, store, _) = published_pair()?;
    let conn = Connection::open(source.path())?;
    let data_version = || conn.query_row("PRAGMA data_version", [], |row| row.get::<_, i64>(0));
    let before = data_version()?;
    let claim = claim_de(&store, &request("first"), &consumer, Duration::from_secs(1))?;
    let resources = resources(root.path())?;
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    assert_eq!(data_version()?, before);
    let read_only =
        Database::open_result_source(source.path(), source.project_id(), Some(&consumer))?;
    assert!(
        read_only
            .append_event("test", None, "forbidden", json!({}))
            .is_err()
    );
    assert!(maintenance_busy(&source)?);
    let target = root.path().join("copy.tsv");
    result.copy(ArtifactKind::Counts, &target, &Fence::never())?;
    assert_eq!(fs::read(&target)?, b"first");
    result.verify_current(&Fence::never())?;
    let corrupted = &result.artifact(ArtifactKind::Counts)?.path;
    crate::generations::make_payload_writable(corrupted)?;
    fs::write(corrupted, b"other")?;
    assert!(
        result
            .copy(
                ArtifactKind::Counts,
                &root.path().join("bad.tsv"),
                &Fence::never()
            )
            .is_err()
    );
    assert!(!root.path().join("bad.tsv").exists());
    assert!(result.verify_current(&Fence::never()).is_err());
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    assert!(find_source(&claim, &consumer, &resources)?.is_none());
    Ok(())
}

#[test]
fn different_requests_and_retired_or_unavailable_sources_never_attach() -> Result<()> {
    let (root, source, consumer, store, _) = published_pair()?;
    let resources = resources(root.path())?;
    let different = claim_de(&store, &request("different"), &consumer, Duration::ZERO)?;
    assert!(find_source(&different, &consumer, &resources)?.is_none());
    let claim = claim_de(&store, &request("first"), &consumer, Duration::ZERO)?;
    publish(&source, "second")?;
    source.generation_gc(GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    })?;
    assert!(find_source(&claim, &consumer, &resources)?.is_none());
    fs::rename(source.path(), source.path().with_extension("saved"))?;
    assert!(find_source(&claim, &consumer, &resources)?.is_none());
    assert!(!source.path().exists());
    Ok(())
}

#[test]
fn request_exclusion_waits_without_resources_and_respects_cancelled_consumers() -> Result<()> {
    use crate::error::{Condition, condition};
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    let root = tempfile::tempdir()?;
    let first = project(&root.path().join("first"))?;
    let second = project(&root.path().join("second"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let held = claim_de(&store, &request("same"), &first, Duration::ZERO)?;
    assert!(claim_de(&store, &request("same"), &second, Duration::from_millis(30)).is_err());
    let mut lease = normalization_lease(&second)?;
    let owned = lease.database();
    let cancelled = AtomicBool::new(false);
    let probe = || {
        if cancelled.load(Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = store
        .claim_result_key(
            OutputGroup::De,
            &SharedResultKey::from_request(&request("same"))?,
            &owned,
            Duration::from_secs(10),
            &Fence::unthrottled(&probe),
            Some(&|| {
                cancelled.store(true, Relaxed);
                Ok(())
            }),
        )
        .err()
        .context("caller cancellation did not stop request exclusion")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    owned.check_job_now()?;
    assert!(second.cancel_job(lease.attempt_id())?);
    let error = claim_de(&store, &request("same"), &owned, Duration::from_secs(10))
        .err()
        .unwrap();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    lease.finish(JobOutcome::Interrupted, None)?;
    drop(held);
    assert!(claim_de(&store, &request("same"), &first, Duration::ZERO).is_ok());
    Ok(())
}

#[test]
fn cancellation_of_a_consumer_fences_foreign_verification_and_copy() -> Result<()> {
    let (root, _, consumer, store, _) = published_pair()?;
    let mut lease = normalization_lease(&consumer)?;
    let owned = lease.database();
    let claim = claim_de(&store, &request("first"), &owned, Duration::ZERO)?;
    let resources = resources(root.path())?;
    let result = find_source(&claim, &owned, &resources)?.unwrap();
    assert!(consumer.cancel_job(lease.attempt_id())?);
    let target = root.path().join("cancelled.tsv");
    let error = result
        .copy(ArtifactKind::Counts, &target, &Fence::never())
        .unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::Cancelled)
    );
    assert!(!target.exists());
    assert!(result.verify_current(&Fence::never()).is_err());
    assert!(find_source(&claim, &owned, &resources).is_err());
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Interrupted, None)?;
    Ok(())
}

#[test]
fn prepared_discovery_is_ineligible_until_the_project_commit_without_finalization() -> Result<()> {
    let (root, source, consumer, store) = result_projects()?;
    let (mut lease, mut generation, records) = preparing(&source, "first")?;
    let claim = claim_de(&store, &request("first"), &lease.database(), Duration::ZERO)?;
    let resources = resources(root.path())?;
    Publication::new(&mut generation, &request("first"), &[]).commit(
        &records,
        &Fence::never(),
        |head| {
            claim.prepare(&lease.database(), head)?;
            assert!(find_source(&claim, &consumer, &resources)?.is_none());
            Ok(())
        },
        |_, ()| Ok(()),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    // Deliberately omit register(): this is the crash-after-project-commit window.
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    let copy = root.path().join("committed.tsv");
    result.copy(ArtifactKind::Counts, &copy, &Fence::never())?;
    assert_eq!(fs::read(copy)?, b"first");
    Ok(())
}

#[test]
fn metadata_admission_releases_idle_capacity_only_after_a_denial() -> Result<()> {
    use crate::resources::{Admission, ResourceRequest};
    use std::cell::RefCell;
    let (root, _source, consumer, store, _head) = published_pair()?;
    let resources = resources(root.path())?;
    let held = match resources.try_reserve(
        "active_index",
        ResourceRequest::compute(0, resources.limits().memory_bytes - 32 * 1024 * 1024),
    )? {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected initial memory wait"),
    };
    let held = RefCell::new(Some(held));
    let claim = claim_de(&store, &request("first"), &consumer, Duration::ZERO)?;
    let result = claim
        .find(
            &consumer,
            &resources,
            0,
            &Fence::never(),
            |source| Ok(Some(source)),
            Some(&|wait| {
                assert_eq!(wait.resource, "memory");
                drop(
                    held.borrow_mut()
                        .take()
                        .context("memory claimant should still be held")?,
                );
                Ok(())
            }),
        )?
        .expect("newly idle capacity must unblock inspection rather than time out");
    assert!(held.borrow().is_none());
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    assert!(
        claim
            .find(
                &consumer,
                &resources,
                0,
                &Fence::never(),
                |source| Ok(Some(source)),
                Some(&|_| panic!("immediate admission must leave idle state alone")),
            )?
            .is_some()
    );
    Ok(())
}

mod analysis;
mod suspension;
