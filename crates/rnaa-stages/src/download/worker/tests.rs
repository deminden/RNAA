use super::*;
use rnaa_core::{LibraryLayout, util::now_rfc3339};
use std::{
    sync::{atomic::AtomicBool, mpsc},
    time::Instant,
};

fn setup() -> Result<(tempfile::TempDir, Database)> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    for accession in ["OWN", "FOREIGN"] {
        db.upsert_run(&RunRecord {
            project_id: db.project_id().into(),
            study_accession: "study".into(),
            source_study_accession: None,
            run_accession: accession.into(),
            sample_accession: None,
            experiment_accession: None,
            library_layout: LibraryLayout::Single,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: Default::default(),
            state: RunState::Resolved,
            last_error: None,
            updated_at: now_rfc3339(),
        })?;
    }
    Ok((root, db))
}

#[test]
fn shutdown_fences_late_registered_claims_and_never_cancels_foreign_producers() -> Result<()> {
    let (root, db) = setup()?;
    let control = Control::default();
    let mut foreign = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Download,
        Some("FOREIGN"),
        &[RunState::Resolved],
    )?
    .unwrap();
    control.stop()?;
    // Simulate stop winning between a successful lease claim and registration.
    let mut own = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Download,
        Some("OWN"),
        &[RunState::Resolved],
    )?
    .unwrap();
    let _registration = control.register(&db, &own)?;
    assert!(own.database().check_job().is_err());
    assert!(foreign.database().check_job().is_ok());
    own.finish(JobOutcome::Failed, Some("pipeline stopped"))?;
    assert_eq!(
        db.job_attempt(own.attempt_id())?.unwrap().state,
        "CANCELLED"
    );
    assert!(
        !db.job_attempt(foreign.attempt_id())?
            .unwrap()
            .cancel_requested
    );
    let attempts = db.list_job_attempts(10)?.len();
    assert!(
        ReqwestDownloader
            .process_run_controlled(
                &db,
                &ProjectPaths::new(root.path()),
                &ProjectConfig::default(),
                &db.get_run("OWN")?.unwrap(),
                &control
            )
            .is_err()
    );
    assert_eq!(db.list_job_attempts(10)?.len(), attempts);
    foreign.finish(JobOutcome::Failed, Some("test complete"))?;
    Ok(())
}

#[test]
fn completed_owner_registration_cannot_cancel_a_newer_token_for_the_same_run() -> Result<()> {
    let (_root, db) = setup()?;
    let control = Control::default();
    let mut first = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Download,
        Some("OWN"),
        &[RunState::Resolved],
    )?
    .unwrap();
    let _registration = control.register(&db, &first)?;
    first.finish(JobOutcome::Failed, Some("first attempt ended"))?;
    drop(first);
    let mut newer = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Download,
        Some("OWN"),
        &[RunState::DownloadFailed],
    )?
    .unwrap();
    control.stop()?;
    assert!(newer.database().check_job().is_ok());
    assert!(
        !db.job_attempt(newer.attempt_id())?
            .unwrap()
            .cancel_requested
    );
    newer.finish(JobOutcome::Failed, Some("test complete"))?;
    Ok(())
}

#[test]
fn shutdown_wakes_the_normal_thirty_second_forever_wait() -> Result<()> {
    let control = Control::default();
    let waiting = control.clone();
    let (tx, rx) = mpsc::channel();
    let handle = thread::spawn(move || {
        tx.send(()).unwrap();
        waiting.wait(Duration::from_secs(30))
    });
    rx.recv_timeout(Duration::from_secs(5))?;
    let start = Instant::now();
    control.stop()?;
    assert!(handle.join().unwrap().unwrap_err().is::<control::Stopped>());
    assert!(start.elapsed() < Duration::from_secs(2));
    Ok(())
}

#[test]
fn a_panicking_worker_cancels_and_joins_siblings_before_join_order_can_block() -> Result<()> {
    let (_root, db) = setup()?;
    let control = Control::default();
    let mut batch = Batch::new(control.clone());
    let (panic_tx, panic_rx) = mpsc::channel();
    batch.spawn(move || {
        panic_rx.recv().unwrap();
        panic!("controlled worker panic");
    })?;
    let ended = Arc::new(AtomicBool::new(false));
    let observed = ended.clone();
    let (ready, started) = mpsc::channel();
    let worker_control = control.clone();
    let worker_db = db.clone();
    batch.spawn(move || {
        let mut lease = JobLease::try_acquire(
            &worker_db,
            rnaa_core::jobs::JobStage::Download,
            Some("OWN"),
            &[RunState::Resolved],
        )
        .unwrap()
        .unwrap();
        let _registration = worker_control.register(&worker_db, &lease).unwrap();
        ready.send(lease.attempt_id().to_owned()).unwrap();
        assert!(worker_control.wait(Duration::from_secs(30)).is_err());
        lease
            .finish(JobOutcome::Failed, Some("sibling shutdown"))
            .unwrap();
        observed.store(true, Ordering::SeqCst);
    })?;
    let attempt = started.recv_timeout(Duration::from_secs(5))?;
    let start = Instant::now();
    panic_tx.send(())?;
    assert!(batch.finish().unwrap_err().to_string().contains("panicked"));
    assert!(start.elapsed() < Duration::from_secs(3));
    assert!(ended.load(Ordering::SeqCst));
    assert_eq!(db.job_attempt(&attempt)?.unwrap().state, "CANCELLED");
    Ok(())
}

#[test]
fn abandoning_a_partly_started_batch_joins_its_owned_workers_and_releases_the_writer() -> Result<()>
{
    let (_root, db) = setup()?;
    let control = Control::default();
    let ended = Arc::new(AtomicBool::new(false));
    let (ready, started) = mpsc::channel();
    let mut attempt = None;
    let mut shutdown_at = None;
    let result = (|| -> Result<()> {
        let mut batch = Batch::new(control.clone());
        let worker_control = control.clone();
        let worker_db = db.clone();
        let observed = ended.clone();
        batch.spawn(move || {
            let mut lease = JobLease::try_acquire(
                &worker_db,
                rnaa_core::jobs::JobStage::Download,
                Some("OWN"),
                &[RunState::Resolved],
            )
            .unwrap()
            .unwrap();
            let _registration = worker_control.register(&worker_db, &lease).unwrap();
            ready.send(lease.attempt_id().to_owned()).unwrap();
            assert!(worker_control.wait(Duration::from_secs(30)).is_err());
            lease
                .finish(JobOutcome::Failed, Some("batch abandoned"))
                .unwrap();
            observed.store(true, Ordering::SeqCst);
        })?;
        attempt = Some(started.recv_timeout(Duration::from_secs(5))?);
        shutdown_at = Some(Instant::now());
        bail!("controlled batch startup failure")
    })();
    assert_eq!(
        result.unwrap_err().to_string(),
        "controlled batch startup failure"
    );
    assert!(shutdown_at.unwrap().elapsed() < Duration::from_secs(3));
    assert!(ended.load(Ordering::SeqCst));
    assert_eq!(
        db.job_attempt(attempt.as_deref().unwrap())?.unwrap().state,
        "CANCELLED"
    );
    let mut next = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Download,
        Some("OWN"),
        &[RunState::DownloadFailed],
    )?
    .unwrap();
    assert!(next.database().check_job().is_ok());
    next.finish(JobOutcome::Failed, Some("test complete"))?;
    Ok(())
}

#[test]
fn shutdown_does_not_release_waiters_before_durable_cancellation_commits() -> Result<()> {
    let (_root, db) = setup()?;
    let control = Control::default();
    let worker_control = control.clone();
    let worker_db = db.clone();
    let (ready, started) = mpsc::channel();
    let (awake, woke) = mpsc::channel();
    let worker = thread::spawn(move || -> Result<String> {
        let mut lease = JobLease::try_acquire(
            &worker_db,
            rnaa_core::jobs::JobStage::Download,
            Some("OWN"),
            &[RunState::Resolved],
        )?
        .unwrap();
        let _registration = worker_control.register(&worker_db, &lease)?;
        ready.send(lease.attempt_id().to_owned())?;
        assert!(worker_control.wait(Duration::from_secs(30)).is_err());
        awake.send(())?;
        lease.finish(JobOutcome::Failed, Some("controlled shutdown"))?;
        Ok(lease.attempt_id().to_owned())
    });
    let attempt = started.recv_timeout(Duration::from_secs(5))?;
    let (locked, lock_ready) = mpsc::channel();
    let (release, unlock) = mpsc::channel();
    let lock_db = db.clone();
    let blocker = thread::spawn(move || {
        lock_db.atomic(|_| {
            locked.send(())?;
            unlock.recv_timeout(Duration::from_secs(5))?;
            Ok(())
        })
    });
    lock_ready.recv_timeout(Duration::from_secs(5))?;
    let stopping = control.clone();
    let stopper = thread::spawn(move || stopping.stop());
    let start = Instant::now();
    while !control.is_stopped() {
        assert!(start.elapsed() < Duration::from_secs(3));
        thread::yield_now();
    }
    let premature = woke.recv_timeout(Duration::from_millis(200));
    release.send(())?;
    blocker.join().unwrap()?;
    stopper.join().unwrap()?;
    let finished = worker.join().unwrap()?;
    assert!(
        matches!(premature, Err(mpsc::RecvTimeoutError::Timeout)),
        "a local stop must not wake an owner before its durable cancellation"
    );
    assert_eq!(finished, attempt);
    assert_eq!(db.job_attempt(&attempt)?.unwrap().state, "CANCELLED");
    Ok(())
}
