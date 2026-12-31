use super::*;
use crate::test_support::run_record;
use crate::{ArtifactKind, ArtifactRecord, ManifestArtifact};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};
use std::sync::{Arc, Barrier};

fn setup() -> Result<(tempfile::TempDir, Database)> {
    let (root, db) = crate::test_support::temp_project()?;
    db.upsert_run(&run_record(&db, "RUN1", RunState::Verified))?;
    Ok((root, db))
}

fn try_fixture_lease(db: &Database, stage: JobStage, state: RunState) -> Result<Option<JobLease>> {
    JobLease::try_acquire(db, stage, Some("RUN1"), &[state])
}

#[test]
fn a_finalization_failure_preserves_the_stage_error() -> Result<()> {
    use crate::error::{Condition, condition};
    let (_root, db) = setup()?;
    let mut lease = JobLease::try_acquire(&db, JobStage::Export, None, &[])?.expect("lease");
    lease
        .database()
        .complete_owned_job(JobOutcome::Succeeded, None)?;
    let result: Result<()> = Err(Condition::InputChanged.with_message("original stage error"));
    let error = lease
        .finish_result(result, |_| JobOutcome::Succeeded)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(error.downcast_ref::<JobFinalizationError>().is_some());
    assert_eq!(
        db.job_attempts([lease.attempt_id()])?[lease.attempt_id()].state,
        "SUCCEEDED"
    );
    Ok(())
}

#[test]
fn a_lock_copy_in_a_child_being_started_does_not_make_the_run_look_busy() -> Result<()> {
    let (_root, db) = setup()?;
    let mut lease = try_fixture_lease(&db, JobStage::Extract, RunState::Verified)?.unwrap();
    // A forked child shares the lock in the same way until it closes its copy.
    let copy = lease._writer_lock.try_clone()?;
    lease.finish(JobOutcome::Failed, None)?;
    drop(lease);
    let child = std::thread::spawn(move || {
        std::thread::sleep(std::time::Duration::from_millis(20));
        drop(copy);
    });
    let state = db.run_state("RUN1")?.unwrap();
    let next = try_fixture_lease(&db, JobStage::Extract, state)?;
    assert!(next.is_some());
    child.join().unwrap();
    // A run that another job really owns is refused without waiting.
    let started = std::time::Instant::now();
    assert!(try_fixture_lease(&db, JobStage::Extract, state)?.is_none());
    assert!(started.elapsed() < std::time::Duration::from_secs(1));
    Ok(())
}

#[test]
fn extraction_owns_the_run_and_inherited_writer_proofs_exclude_recovery_and_other_stages()
-> Result<()> {
    let (_root, db) = setup()?;
    let lease = try_fixture_lease(&db, JobStage::Extract, RunState::Verified)?.unwrap();
    let proofs = lease._writer_lock.try_clone()?;
    let stale = lease.database();
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::ExtractRunning);
    assert!(
        stale
            .check_job_scope(JobStage::Extract, Some("RUN1"))
            .is_ok()
    );
    assert!(
        stale
            .check_job_scope(JobStage::Quant, Some("RUN1"))
            .is_err()
    );
    assert!(
        stale
            .check_job_scope(JobStage::Extract, Some("OTHER"))
            .is_err()
    );
    for stage in ["extract", "download", "preprocess", "quant", "retention"] {
        assert!(
            try_fixture_lease(&db, stage.parse().unwrap(), RunState::ExtractRunning)?.is_none()
        );
    }
    let attempts = db.job_attempts([lease.attempt_id()])?;
    let attempt = &attempts[lease.attempt_id()];
    assert_eq!(db.recover_jobs_with(|| Ok(attempt.lease_expires_ms))?, 0);
    drop(lease);
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::ExtractFailed);
    assert_eq!(
        crate::error::condition(&stale.check_job().unwrap_err()),
        Some(crate::error::Condition::Cancelled)
    );
    assert!(try_fixture_lease(&db, JobStage::Extract, RunState::ExtractFailed)?.is_none());
    drop(proofs);
    assert!(try_fixture_lease(&db, JobStage::Extract, RunState::ExtractFailed)?.is_some());
    Ok(())
}

#[test]
fn retention_owns_the_run_without_changing_completed_progress() -> Result<()> {
    let (_root, db) = setup()?;
    db.set_run_state("RUN1", RunState::QuantDone, None)?;
    let mut lease = try_fixture_lease(&db, JobStage::Retention, RunState::QuantDone)?.unwrap();
    let owned = lease.database();
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    assert!(try_fixture_lease(&db, JobStage::Quant, RunState::QuantDone)?.is_none());
    lease.finish(JobOutcome::Failed, Some("cleanup failed"))?;
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    assert!(
        owned
            .append_event("retention", Some("RUN1"), "stale", serde_json::json!({}))
            .is_err()
    );
    let base = lease.finish_and_release(JobOutcome::Failed, None)?;
    let next = try_fixture_lease(&base, JobStage::Retention, RunState::QuantDone)?.unwrap();
    assert!(db.cancel_job(next.attempt_id())?);
    assert_eq!(
        crate::error::condition(&next.database().check_job().unwrap_err()),
        Some(crate::error::Condition::Cancelled)
    );
    drop(next);
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    assert_eq!(db.list_job_attempts(1)?[0].state, "CANCELLED");
    Ok(())
}

#[test]
fn extraction_source_selection_owns_the_run_without_claiming_reads_are_ready() -> Result<()> {
    let (_root, db) = setup()?;
    for state in [RunState::ExtractPending, RunState::QuantDone] {
        db.set_run_state("RUN1", state, None)?;
        let mut lease = try_fixture_lease(&db, JobStage::ExtractSource, state)?.unwrap();
        let first = lease.attempt_id().to_owned();
        assert_eq!(db.run_state("RUN1")?.unwrap(), state);
        for other in [
            "extract_source",
            "extract",
            "download",
            "preprocess",
            "quant",
            "retention",
        ] {
            assert!(try_fixture_lease(&db, other.parse().unwrap(), state)?.is_none());
        }
        assert!(db.cancel_job(&first)?);
        lease.finish(JobOutcome::Failed, Some("cancelled metadata selection"))?;
        drop(lease);
        assert_eq!(db.run_state("RUN1")?.unwrap(), state);
        let mut next = try_fixture_lease(&db, JobStage::ExtractSource, state)?.unwrap();
        assert_ne!(db.latest_run_job("RUN1")?.unwrap().attempt_id, first);
        let attempts = db.job_attempts([first.as_str()])?;
        let observed = &attempts[&first];
        assert_eq!(observed.state, "CANCELLED");
        assert!(observed.cancel_requested);
        next.finish(JobOutcome::Succeeded, None)?;
        assert_eq!(db.run_state("RUN1")?.unwrap(), state);
    }
    Ok(())
}

#[test]
fn competing_claims_execute_once_and_stale_queue_entries_do_not_restart() -> Result<()> {
    let (_root, db) = setup()?;
    let barrier = Arc::new(Barrier::new(8));
    let mut handles = Vec::new();
    for _ in 0..8 {
        let db = db.clone();
        let barrier = Arc::clone(&barrier);
        handles.push(thread::spawn(move || -> Result<bool> {
            barrier.wait();
            let Some(mut job) = try_fixture_lease(&db, JobStage::Quant, RunState::Verified)? else {
                return Ok(false);
            };
            job.database()
                .set_run_state("RUN1", RunState::QuantDone, None)?;
            job.finish(JobOutcome::Succeeded, None)?;
            Ok(true)
        }));
    }
    let mut claims = 0;
    for handle in handles {
        claims += usize::from(handle.join().unwrap()?);
    }
    assert_eq!(claims, 1);
    assert_eq!(db.list_job_attempts(100)?.len(), 1);
    assert!(try_fixture_lease(&db, JobStage::Quant, RunState::Verified)?.is_none());
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    Ok(())
}

#[test]
fn expired_live_writer_is_not_recovered_and_stale_writes_are_fenced() -> Result<()> {
    let (_root, db) = setup()?;
    let lease = try_fixture_lease(&db, JobStage::Quant, RunState::Verified)?.unwrap();
    let stale = lease.database();
    stale.set_job_request(&"a".repeat(64))?;
    let error = stale.set_job_request(&"b".repeat(64)).unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::InputChanged)
    );
    db.write(|connection| {
        connection.execute("UPDATE job_attempts SET lease_expires_ms = 0", [])?;
        Ok(())
    })?;
    assert_eq!(db.recover_jobs()?, 0);
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantRunning);
    assert!(
        stale
            .set_run_state("RUN1", RunState::QuantDone, None)
            .is_err()
    );
    assert!(try_fixture_lease(&db, JobStage::Quant, RunState::QuantRunning)?.is_none());
    drop(lease);
    let mut next = try_fixture_lease(&db, JobStage::Quant, RunState::QuantFailed)?.unwrap();
    next.database()
        .set_run_state("RUN1", RunState::QuantDone, None)?;
    next.finish(JobOutcome::Succeeded, None)?;
    assert!(
        stale
            .set_run_state("RUN1", RunState::QuantFailed, Some("stale worker"))
            .is_err()
    );
    assert!(
        stale
            .append_event(
                "quant",
                Some("RUN1"),
                "stale completion",
                serde_json::json!({})
            )
            .is_err()
    );
    assert!(
        stale
            .record_artifact(&ArtifactRecord::local(
                db.project_id(),
                Some("RUN1"),
                ArtifactKind::Manifest,
                ManifestArtifact::from_sha256(
                    "MANIFEST",
                    std::path::Path::new("/stale-manifest"),
                    "x".into(),
                    1,
                ),
            ))
            .is_err()
    );
    assert!(db.list_artifacts()?.is_empty());
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    let attempts = db.list_job_attempts(10)?;
    assert_eq!(attempts[0].fencing_token, 2);
    assert_eq!(attempts[0].state, "SUCCEEDED");
    assert_eq!(attempts[1].state, "INTERRUPTED");
    Ok(())
}

#[test]
fn heartbeat_renews_and_cancellation_rejects_completion() -> Result<()> {
    let (_root, db) = setup()?;
    let mut lease = try_fixture_lease(&db, JobStage::Quant, RunState::Verified)?.unwrap();
    lease.stop_heartbeat();
    let first = db.list_job_attempts(1)?.remove(0);
    let tick = first.heartbeat_ms + 1_000;
    db.write(|connection| lease.identity.renew(connection, || Ok(tick)))?;
    let renewed = db.list_job_attempts(1)?.remove(0);
    assert_eq!(renewed.heartbeat_ms, tick);
    assert_eq!(renewed.lease_expires_ms, first.lease_expires_ms + 1_000);
    let error = db
        .write(|connection| {
            lease
                .identity
                .renew(connection, || Ok(renewed.lease_expires_ms))
        })
        .unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::Cancelled)
    );
    assert!(db.cancel_job(lease.attempt_id())?);
    let error = db
        .write(|connection| lease.identity.renew(connection, || Ok(tick + 1)))
        .unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::Cancelled)
    );
    assert!(
        lease
            .database()
            .set_run_state("RUN1", RunState::QuantDone, None)
            .is_err()
    );
    assert!(lease.finish(JobOutcome::Succeeded, None).is_err());
    drop(lease);
    let job = db.list_job_attempts(1)?.remove(0);
    assert_eq!(job.state, "CANCELLED");
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantFailed);
    assert!(!db.cancel_job(&job.attempt_id)?);
    Ok(())
}

#[test]
fn live_analysis_is_not_recovered_and_analysis_stages_exclude_each_other() -> Result<()> {
    let (_root, db) = setup()?;
    db.set_run_state("RUN1", RunState::QuantDone, None)?;
    let mut lease = JobLease::try_acquire(&db, crate::jobs::JobStage::Deseq2, None, &[])?.unwrap();
    let owned = lease.database();
    owned.set_project_stage_state("deseq2", crate::ProjectStageState::Running, None)?;
    assert_eq!(db.recover_jobs()?, 0);
    assert!(JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.is_none());
    assert!(JobLease::try_acquire(&db, crate::jobs::JobStage::Resolve, None, &[])?.is_none());
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
    owned.set_project_stage_state("deseq2", crate::ProjectStageState::Done, None)?;
    lease.finish(JobOutcome::Succeeded, None)?;
    drop(lease);
    assert!(JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.is_some());
    Ok(())
}

#[test]
fn crash_worker_process() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_TEST_CRASH_JOB_ROOT") else {
        return Ok(());
    };
    let root = std::path::Path::new(&root);
    let db = Database::open(root)?;
    let mut lease = try_fixture_lease(&db, JobStage::Quant, RunState::Verified)?.unwrap();
    lease.stop_heartbeat();
    park_ready(lease.attempt_id())
}

#[test]
fn killed_process_releases_writer_lock_and_expired_attempt_can_retry() -> Result<()> {
    let (root, db) = setup()?;
    let (mut child, attempt_id) = spawn_logged(
        root.path(),
        "jobs::tests::crash_worker_process",
        |command| {
            command.env("RNAA_TEST_CRASH_JOB_ROOT", root.path());
        },
    )?;
    let attempt = db.list_job_attempts(1)?.remove(0);
    assert_eq!(attempt.attempt_id, attempt_id);
    assert_eq!(db.recover_jobs_with(|| Ok(attempt.lease_expires_ms))?, 0);
    assert!(try_fixture_lease(&db, JobStage::Quant, RunState::QuantRunning)?.is_none());
    child.terminate()?;
    assert_eq!(
        db.recover_jobs_with(|| Ok(attempt.lease_expires_ms - 1))?,
        0,
        "unexpired leases are not presumed abandoned"
    );
    assert_eq!(db.recover_jobs_with(|| Ok(attempt.lease_expires_ms))?, 1);
    assert_eq!(db.recover_jobs_with(|| Ok(attempt.lease_expires_ms))?, 0);
    assert_eq!(
        db.list_events(20)?
            .iter()
            .filter(|event| {
                event.message == "expired worker recovered"
                    && event.context["attempt_id"] == attempt_id
            })
            .count(),
        1,
    );
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantFailed);
    let mut next = try_fixture_lease(&db, JobStage::Quant, RunState::QuantFailed)?.unwrap();
    next.database()
        .set_run_state("RUN1", RunState::QuantDone, None)?;
    next.finish(JobOutcome::Succeeded, None)?;
    let jobs = db.list_job_attempts(10)?;
    assert_eq!(jobs[0].fencing_token, 2);
    assert_eq!(jobs[1].state, "INTERRUPTED");
    Ok(())
}
#[test]
fn reference_jobs_have_independent_ownership_inside_an_analysis_and_fence_stale_children()
-> Result<()> {
    let (_root, db) = setup()?;
    let mut parent =
        JobLease::try_acquire(&db, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = parent.database();
    let mut reference = JobLease::try_acquire_reference(&owned, "custom_reference")?.unwrap();
    let stale = reference.database();
    assert!(JobLease::try_acquire_reference(&owned, "custom_reference")?.is_none());
    assert!(JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.is_none());
    assert!(
        owned
            .atomic(|db| JobLease::try_acquire_reference(db, "another"))
            .is_err()
    );
    assert!(JobLease::try_acquire_reference(&owned, "../escape").is_err());
    reference.finish(JobOutcome::Succeeded, None)?;
    drop(reference);
    assert!(
        stale
            .append_event("refs", None, "late", serde_json::json!({}))
            .is_err()
    );
    owned.check_job()?;
    assert!(db.cancel_job(parent.attempt_id())?);
    assert!(JobLease::try_acquire_reference(&owned, "another").is_err());
    parent.finish(JobOutcome::Failed, Some("cancelled"))?;
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::Verified);
    Ok(())
}

#[test]
fn latest_run_job_uses_its_resource_fence_not_a_truncated_global_history() -> Result<()> {
    let (_root, db) = setup()?;
    assert!(db.latest_run_job("RUN1")?.is_none());
    let first = try_fixture_lease(&db, JobStage::Quant, RunState::Verified)?.unwrap();
    let original = db.latest_run_job("RUN1")?.unwrap();
    assert_eq!(original.attempt_id, first.attempt_id());
    assert_eq!(original.state, "RUNNING");
    assert!(db.cancel_job(first.attempt_id())?);
    drop(first);
    assert_eq!(db.latest_run_job("RUN1")?.unwrap().state, "CANCELLED");
    let second = try_fixture_lease(&db, JobStage::Quant, RunState::QuantFailed)?.unwrap();
    let mut peer = db.get_run_for_ingest("RUN1")?.unwrap();
    peer.run_accession = "RUN2".into();
    peer.state = RunState::Verified;
    db.upsert_run(&peer)?;
    let other = JobLease::try_acquire(
        &db,
        crate::jobs::JobStage::Quant,
        Some("RUN2"),
        &[RunState::Verified],
    )?
    .unwrap();
    assert_eq!(db.list_job_attempts(1)?[0].attempt_id, other.attempt_id());
    let current = db.latest_run_job("RUN1")?.unwrap();
    assert_eq!(current.attempt_id, second.attempt_id());
    assert!(current.fencing_token > original.fencing_token);
    assert_eq!(current.run_accession.as_deref(), Some("RUN1"));
    assert!(db.latest_run_job("missing")?.is_none());

    let batch = db.job_attempts([
        original.attempt_id.as_str(),
        current.attempt_id.as_str(),
        "missing",
    ])?;
    assert_eq!(batch.len(), 2);
    assert_eq!(batch[&original.attempt_id].state, "CANCELLED");
    assert!(batch[&original.attempt_id].cancel_requested);
    assert_eq!(batch[&current.attempt_id].state, "RUNNING");
    let active = db
        .latest_running_jobs(&[JobStage::Quant])?
        .into_iter()
        .map(|job| job.attempt_id)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        active,
        std::collections::BTreeSet::from([current.attempt_id, other.attempt_id().into()])
    );
    assert!(db.latest_running_jobs(&[JobStage::Extract])?.is_empty());
    Ok(())
}

#[test]
fn a_run_that_nobody_works_on_any_more_begins_again() -> Result<()> {
    let (_root, db) = setup()?;
    db.set_run_state("RUN1", RunState::Resolved, None)?;
    let lease = try_fixture_lease(&db, JobStage::Download, RunState::Resolved)?.unwrap();
    assert_eq!(db.recover_jobs()?, 0);
    assert_eq!(db.run_state("RUN1")?, Some(RunState::Downloading));
    // A catalog that was put together from an older copy can lack the attempt.
    db.write(|connection| Ok(connection.execute("DELETE FROM job_attempts", [])?))?;
    std::mem::forget(lease);
    assert_eq!(db.recover_jobs()?, 1);
    let run = db.get_run_for_ingest("RUN1")?.unwrap();
    assert_ne!(run.state, RunState::Downloading);
    let error = run.last_error.unwrap();
    assert!(error.contains("no command worked on it"), "{error}");
    assert_eq!(db.recover_jobs()?, 0);
    Ok(())
}
