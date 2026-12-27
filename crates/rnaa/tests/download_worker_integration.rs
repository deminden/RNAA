//! The pipeline's owned download handle joins real transfers on failure/drop.
use crate::support::catalog::annotated_run;
use crate::support::download;
use crate::support::project::configure_project;
use crate::support::recovery_fixture as fixture;
#[path = "download_worker/publication.rs"]
mod publication;
use anyhow::{Result, bail};
use fixture::{Source, reads};
use rnaa_ingest::download::spawn_worker;
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RemoteFile, RemoteFileKind, RunState,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::{ExecutionResources, ReservationOwner, ResourceRequest},
};
use std::{
    sync::{atomic::Ordering, mpsc},
    thread,
    time::{Duration, Instant},
};

fn setup(root: &std::path::Path, source: &Source) -> (ProjectPaths, Database, ProjectConfig) {
    let (paths, db) = download::setup(root);
    let config = configure_project(&paths, &db, |config| {
        config.resources.cpu_threads = 1;
        config.resources.memory_mb = 512;
        config.resources.disk_headroom_mb = 0;
        config.resources.wait_seconds = 30;
        config.download.retries = 5;
        config.download.read_timeout_seconds = 2;
        config.download.max_transfer_seconds = 30;
    });
    download::choose(
        &db,
        vec![RemoteFile {
            url: source.url.clone(),
            md5: None,
            bytes: Some(reads().len() as u64),
            kind: RemoteFileKind::Fastq,
            basename: "reads.fastq".into(),
            layout_change: None,
        }],
    );
    (paths, db, config)
}
fn wait(ready: impl FnMut() -> bool) {
    rnaa_runtime::test_wait::until(Duration::from_secs(10), "download boundary", ready);
}

#[test]
fn pipeline_error_joins_a_stalled_body_preserves_old_download_and_leaves_foreign_owner_alive()
-> Result<()> {
    let source = Source::new();
    let root = tempfile::tempdir()?;
    let (paths, db, config) = setup(root.path(), &source);
    spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?.finish()?;
    let original = download::head(&db);
    let mut foreign_run = annotated_run(&db, "RUN1");
    foreign_run.run_accession = "FOREIGN".into();
    foreign_run.remote_files.clear();
    foreign_run.state = RunState::Resolved;
    db.upsert_run(&foreign_run)?;
    let mut foreign = JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Download,
        Some("FOREIGN"),
        &[RunState::Resolved],
    )?
    .unwrap();
    // Bound this test even if a broken handle waits on the foreign owner.
    // Correct shutdown returns before this safety release fires.
    let (release_foreign, foreign_wait) = mpsc::channel();
    let watchdog = thread::spawn(move || {
        if foreign_wait.recv_timeout(Duration::from_secs(10)).is_err() {
            let _ = foreign.finish(JobOutcome::Failed, Some("test shutdown timed out"));
        }
        foreign
    });
    source.alternate.store(true, Ordering::SeqCst);
    source.set_body_paused(true);
    // A selected immutable snapshot is reusable without rereading an unchecksummed
    // origin. Select a new descriptor so this replacement must actually transfer.
    let mut replacement = annotated_run(&db, "RUN1");
    replacement.remote_files[0].basename = "replacement.fastq".into();
    replacement.state = RunState::Resolved;
    db.upsert_run(&replacement)?;
    let mut cancelled = None;
    let mut shutdown_at = None;
    let result = (|| -> Result<()> {
        let worker = spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?;
        source.wait_for_paused_body();
        assert!(!worker.is_finished(), "worker exited at body gate");
        cancelled = Some(db.latest_run_job("RUN1")?.unwrap().attempt_id);
        shutdown_at = Some(Instant::now());
        bail!("controlled pipeline failure")
    })();
    let _ = release_foreign.send(());
    let mut foreign = watchdog.join().unwrap();
    assert!(shutdown_at.unwrap().elapsed() < Duration::from_secs(5));
    assert_eq!(
        result.unwrap_err().to_string(),
        "controlled pipeline failure"
    );
    let cancelled_id = cancelled.as_deref().unwrap();
    let attempts = db.job_attempts([cancelled_id, foreign.attempt_id()])?;
    let cancelled = &attempts[cancelled_id];
    assert_eq!(cancelled.state, "CANCELLED");
    assert!(cancelled.cancel_requested);
    assert_eq!(download::head(&db), original);
    assert!(db.verify_generation_head(&original)?);
    assert!(foreign.database().check_job().is_ok());
    assert!(!attempts[foreign.attempt_id()].cancel_requested);
    let pool = rnaa_storage::resources::ResourcePool::open(std::path::Path::new(
        &config.resources.pool_root,
    ))?;
    assert!(pool.snapshot()?.reservations.is_empty());
    assert_eq!(
        db.list_job_attempts(100)?
            .iter()
            .filter(|job| job.run_accession.as_deref() == Some("RUN1"))
            .count(),
        2
    );
    source.set_body_paused(false);
    foreign.finish(JobOutcome::Failed, Some("test complete"))?;
    // Exclude the intentionally unfinished foreign fixture from this retry.
    db.set_run_state("FOREIGN", RunState::Verified, None)?;
    spawn_worker(db.clone(), paths, config, 1)?.finish()?;
    let replacement = download::head(&db);
    assert_ne!(replacement, original);
    assert!(db.verify_generation_head(&replacement)?);
    assert!(db.verify_generation_head(&original)?);
    Ok(())
}

#[test]
fn dropping_a_follower_does_not_cancel_the_other_downloader_or_publish_a_duplicate() -> Result<()> {
    let source = Source::new();
    source.set_body_paused(true);
    let root = tempfile::tempdir()?;
    let (paths, db, mut config) = setup(root.path(), &source);
    config.download.read_timeout_seconds = 30;
    let first = spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?;
    source.wait_for_paused_body();
    let attempt = db.latest_run_job("RUN1")?.unwrap().attempt_id;
    let follower = spawn_worker(db.clone(), paths, config, 1)?;
    let start = Instant::now();
    drop(follower);
    assert!(start.elapsed() < Duration::from_secs(3));
    let attempts = db.job_attempts([attempt.as_str()])?;
    let current = &attempts[&attempt];
    assert_eq!(current.state, "RUNNING");
    assert!(!current.cancel_requested);
    assert!(db.generation_head(OutputGroup::Download, "RUN1")?.is_none());
    source.set_body_paused(false);
    first.finish()?;
    assert_eq!(db.list_job_attempts(100)?.len(), 1);
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::Verified);
    assert!(db.verify_generation_head(&download::head(&db))?);
    Ok(())
}

#[test]
fn dropping_a_worker_waiting_for_shared_memory_releases_ownership_without_http() -> Result<()> {
    let source = Source::new();
    let root = tempfile::tempdir()?;
    let (paths, db, config) = setup(root.path(), &source);
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(root.path(), "test", "capacity-gate", None),
    )?;
    let hold = resources.reserve(
        "all-memory",
        ResourceRequest::compute(0, 512 * 1024 * 1024),
        &rnaa_storage::Fence::never(),
    )?;
    let worker = spawn_worker(db.clone(), paths, config, 1)?;
    wait(|| {
        db.list_events(100)
            .unwrap()
            .iter()
            .any(|event| event.message == "download started")
    });
    let attempt = db.latest_run_job("RUN1")?.unwrap().attempt_id;
    let start = Instant::now();
    drop(worker);
    assert!(start.elapsed() < Duration::from_secs(3));
    assert_eq!(source.request_count(), 0);
    assert_eq!(
        db.job_attempts([attempt.as_str()])?[attempt.as_str()].state,
        "CANCELLED"
    );
    assert!(db.generation_head(OutputGroup::Download, "RUN1")?.is_none());
    assert_eq!(resources.pool().snapshot()?.reservations.len(), 1);
    drop(hold);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
