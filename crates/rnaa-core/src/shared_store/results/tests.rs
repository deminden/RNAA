use super::*;
use crate::generations::{Generation, GenerationGcOptions, GenerationHead};
use crate::jobs::{JobLease, JobOutcome};
use crate::resources::{ExecutionResources, ReservationOwner};
use crate::{ArtifactKind, ArtifactRecord, ManifestArtifact, ProjectConfig};
use serde_json::json;

fn request(value: &str) -> StageRequest<Value> {
    StageRequest {
        schema_version: 1,
        stage: "normalize".into(),
        algorithm_version: 1,
        engines: Default::default(),
        parameters: json!({"scientific_value":value}),
        inputs: vec![],
        dependencies: Default::default(),
    }
}
fn project(root: &Path) -> Result<Database> {
    fs::create_dir_all(root)?;
    Database::create(root, &ProjectConfig::default())
}
fn resources(root: &Path) -> Result<ExecutionResources> {
    let config = crate::resources::ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    ExecutionResources::open(
        &config,
        ReservationOwner {
            project_root: root.into(),
            attempt_id: "inspection".into(),
            stage: "test.shared".into(),
            run_accession: None,
        },
    )
}
fn preparing(db: &Database, value: &str) -> Result<(JobLease, Generation, Vec<ArtifactRecord>)> {
    let lease = JobLease::try_acquire(db, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    owned.set_job_request(&request(value).digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De, "normalize")?;
    let file = generation.head().payload_path.join("counts.tsv");
    fs::write(&file, value)?;
    let witness = ManifestArtifact::snapshot("COUNTS", &file)?;
    let records = [ArtifactRecord {
        project_id: db.project_id().into(),
        run_accession: None,
        kind: ArtifactKind::Counts,
        path: witness.path,
        blob_id: None,
        shared_path: None,
        checksum_type: witness.checksum_type,
        checksum: witness.checksum,
        bytes: witness.bytes,
        created_at: now_rfc3339(),
    }];
    generation.seal_request(&[file], &request(value), &[])?;
    Ok((lease, generation, records.to_vec()))
}
fn publish(db: &Database, value: &str) -> Result<GenerationHead> {
    let (mut lease, mut generation, records) = preparing(db, value)?;
    let head = generation.head().clone();
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(head)
}

#[test]
fn complete_source_is_pinned_read_only_and_consumed_bytes_are_verified() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    let conn = Connection::open(source.path())?;
    let pins: i64 = conn.query_row("SELECT count(*) FROM generation_store_pins", [], |r| {
        r.get(0)
    })?;
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &consumer,
        Duration::from_secs(1),
    )?;
    let resources = resources(root.path())?;
    let result = claim.find(&consumer, &resources)?.unwrap();
    assert_eq!(
        conn.query_row("SELECT count(*) FROM generation_store_pins", [], |r| r
            .get::<_, i64>(0))?,
        pins
    );
    let read_only =
        Database::open_result_source(source.path(), source.project_id(), Some(&consumer))?;
    assert!(
        read_only
            .append_event("test", None, "forbidden", json!({}))
            .is_err()
    );
    assert!(
        source
            .generation_gc(GenerationGcOptions {
                apply: false,
                purge_expired: false,
                trash_days: 7
            })?
            .busy
    );
    let target = root.path().join("copy.tsv");
    result.copy(ArtifactKind::Counts, &target)?;
    assert_eq!(fs::read(&target)?, b"first");
    result.verify_current()?;
    fs::write(
        result.artifact(ArtifactKind::Counts)?.path.clone(),
        b"other",
    )?;
    assert!(
        result
            .copy(ArtifactKind::Counts, &root.path().join("bad.tsv"))
            .is_err()
    );
    assert!(!root.path().join("bad.tsv").exists());
    assert!(result.verify_current().is_err());
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    assert!(claim.find(&consumer, &resources)?.is_none());
    Ok(())
}

#[test]
fn different_requests_and_retired_or_unavailable_sources_never_attach() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    let resources = resources(root.path())?;
    let different = store.claim_result(
        OutputGroup::De,
        &request("different"),
        &consumer,
        Duration::ZERO,
    )?;
    assert!(different.find(&consumer, &resources)?.is_none());
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &consumer,
        Duration::ZERO,
    )?;
    publish(&source, "second")?;
    source.generation_gc(GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    })?;
    assert!(claim.find(&consumer, &resources)?.is_none());
    fs::rename(source.path(), source.path().with_extension("saved"))?;
    assert!(claim.find(&consumer, &resources)?.is_none());
    assert!(!source.path().exists());
    Ok(())
}

#[test]
fn request_exclusion_waits_without_resources_and_respects_cancelled_consumers() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = project(&root.path().join("first"))?;
    let second = project(&root.path().join("second"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let held = store.claim_result(OutputGroup::De, &request("same"), &first, Duration::ZERO)?;
    assert!(
        store
            .claim_result(
                OutputGroup::De,
                &request("same"),
                &second,
                Duration::from_millis(30)
            )
            .is_err()
    );
    let mut lease =
        JobLease::try_acquire(&second, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    assert!(second.cancel_job(lease.attempt_id())?);
    let error = store
        .claim_result(
            OutputGroup::De,
            &request("same"),
            &owned,
            Duration::from_secs(10),
        )
        .err()
        .unwrap();
    assert!(error.to_string().contains("cancelled"));
    lease.finish(JobOutcome::Interrupted, None)?;
    drop(held);
    assert!(
        store
            .claim_result(OutputGroup::De, &request("same"), &first, Duration::ZERO)
            .is_ok()
    );
    Ok(())
}

#[test]
fn cancellation_of_a_consumer_fences_foreign_verification_and_copy() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    let mut lease =
        JobLease::try_acquire(&consumer, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    let claim = store.claim_result(OutputGroup::De, &request("first"), &owned, Duration::ZERO)?;
    let resources = resources(root.path())?;
    let result = claim.find(&owned, &resources)?.unwrap();
    assert!(consumer.cancel_job(lease.attempt_id())?);
    let target = root.path().join("cancelled.tsv");
    assert!(
        result
            .copy(ArtifactKind::Counts, &target)
            .unwrap_err()
            .to_string()
            .contains("cancelled")
    );
    assert!(!target.exists());
    assert!(result.verify_current().is_err());
    assert!(claim.find(&owned, &resources).is_err());
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Interrupted, None)?;
    Ok(())
}

#[test]
fn prepared_discovery_is_ineligible_until_the_project_commit_without_finalization() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let (mut lease, mut generation, records) = preparing(&source, "first")?;
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &lease.database(),
        Duration::ZERO,
    )?;
    claim.prepare(&lease.database(), generation.head())?;
    let resources = resources(root.path())?;
    assert!(claim.find(&consumer, &resources)?.is_none());
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    // Deliberately omit register(): this is the crash-after-project-commit window.
    let result = claim.find(&consumer, &resources)?.unwrap();
    let copy = root.path().join("committed.tsv");
    result.copy(ArtifactKind::Counts, &copy)?;
    assert_eq!(fs::read(copy)?, b"first");
    Ok(())
}

#[test]
fn metadata_admission_releases_newly_idle_capacity_after_its_initial_check() -> Result<()> {
    use crate::resources::{Admission, ResourceRequest};
    use std::cell::{Cell, RefCell};
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    store.register_result(&source, &publish(&source, "first")?)?;
    let resources = resources(root.path())?;
    let held = match resources.try_reserve(
        "active_index",
        ResourceRequest {
            memory_bytes: resources.limits().memory_bytes - 32 * 1024 * 1024,
            ..Default::default()
        },
    )? {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected initial memory wait"),
    };
    let held = RefCell::new(Some(held));
    let checks = Cell::new(0);
    let claim = store.claim_result(
        OutputGroup::De,
        &request("first"),
        &consumer,
        Duration::ZERO,
    )?;
    let result = claim
        .find_checked(&consumer, &resources, &|_| Ok(true), &|| {
            checks.set(checks.get() + 1);
            if checks.get() >= 3 {
                held.borrow_mut().take();
            }
            Ok(())
        })?
        .expect("newly idle capacity must unblock inspection rather than time out");
    assert!(checks.get() >= 3);
    assert!(held.borrow().is_none());
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

mod analysis;
mod suspension;
