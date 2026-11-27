use super::*;
use rnaa_storage::LibraryLayout;
use std::{
    sync::{
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    time::Instant,
};

fn setup() -> Result<(tempfile::TempDir, Database)> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    for accession in ["OWN", "FOREIGN"] {
        db.upsert_run(&crate::test_support::run_record(
            db.project_id(),
            accession,
            LibraryLayout::Single,
            RunState::Resolved,
        ))?;
    }
    Ok((root, db))
}

fn claim(db: &Database, run: &str, state: RunState) -> Result<JobLease> {
    JobLease::try_acquire(
        db,
        rnaa_storage::jobs::JobStage::Download,
        Some(run),
        &[state],
    )?
    .context("missing fixture download lease")
}

fn spawn_waiting_worker(
    batch: &mut Batch,
    control: Control,
    db: Database,
    ready: mpsc::Sender<String>,
    ended: Arc<AtomicBool>,
    failure: &'static str,
) -> Result<()> {
    batch.spawn(move || {
        let mut lease = claim(&db, "OWN", RunState::Resolved).unwrap();
        let _registration = control.register(&db, &lease).unwrap();
        ready.send(lease.attempt_id().to_owned()).unwrap();
        assert!(control.wait(Duration::from_secs(30)).is_err());
        lease.finish(JobOutcome::Failed, Some(failure)).unwrap();
        ended.store(true, Ordering::SeqCst);
    })
}

#[test]
fn shutdown_fences_late_registered_claims_and_never_cancels_foreign_producers() -> Result<()> {
    let (root, db) = setup()?;
    let control = Control::default();
    let mut foreign = claim(&db, "FOREIGN", RunState::Resolved)?;
    control.stop()?;
    // Simulate stop winning between a successful lease claim and registration.
    let mut own = claim(&db, "OWN", RunState::Resolved)?;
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
        process_run_controlled(
            &db,
            &ProjectPaths::new(root.path()),
            &ProjectConfig::default(),
            "OWN",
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
    let mut first = claim(&db, "OWN", RunState::Resolved)?;
    let _registration = control.register(&db, &first)?;
    first.finish(JobOutcome::Failed, Some("first attempt ended"))?;
    drop(first);
    let mut newer = claim(&db, "OWN", RunState::DownloadFailed)?;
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
    let (finished, done) = mpsc::channel();
    let handle = thread::spawn(move || {
        rnaa_runtime::test_wait::observe("download idle wait", tx);
        finished
            .send(waiting.wait(Duration::from_secs(30)))
            .unwrap();
    });
    rx.recv_timeout(Duration::from_secs(5))?;
    let started = Instant::now();
    control.stop()?;
    let remaining = Duration::from_secs(2).saturating_sub(started.elapsed());
    let error = done.recv_timeout(remaining)?.unwrap_err();
    assert!(error.is::<control::Stopped>());
    handle.join().unwrap();
    Ok(())
}

#[test]
fn archive_publication_rejects_a_same_size_change_after_transfer() -> Result<()> {
    use crate::test_resources;
    use rnaa_storage::{error::condition, resources::ExecutionResources};

    let (root, db) = setup()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let mut config = ProjectConfig::default();
    config.download.prefer = DownloadPreference::Sra;
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.disk_headroom_mb = 64;
    let mut run = db.get_run("OWN")?.unwrap();
    let remote = RemoteFile {
        url: "http://fixture.invalid/reads.sra".into(),
        basename: "reads.sra".into(),
        md5: None,
        bytes: Some(8),
        kind: RemoteFileKind::Sra,
    };
    run.remote_files = vec![remote.clone()];
    db.upsert_run(&run)?;

    let mut lease = claim(&db, "OWN", RunState::Resolved)?;
    let owned = lease.database();
    let fence = owned.job_fence();
    let attempt = Attempt::capture(&owned, &paths, &config, &run, &fence)?;
    let admission = ExecutionResources::open(
        &config.resources,
        test_resources::owner(
            fs::canonicalize(root.path())?,
            "download",
            lease.attempt_id(),
            Some(&run.run_accession),
        ),
    )?;
    let transfer = paths.download_transfer_dir(&run.run_accession, &attempt.digest);
    let directory = transfer.join("raw");
    fs::create_dir_all(&directory)?;
    let path = directory.join(&remote.basename);
    fs::write(&path, b"original")?;
    let expected = ManifestArtifact::snapshot("SRA", &path)?;
    let receipt = crate::http_transfer::Checkpoint::completed_fixture(&remote, &expected);
    fs::write(
        path.with_added_extension("rnaa-verified.json"),
        serde_json::to_vec(&json!({"http":receipt}))?,
    )?;
    fs::write(&path, b"replaced")?;
    let cached = CachedFile {
        artifact: files::verified_file(&remote, &path, expected.checksum, expected.bytes),
        private_file: None,
        fastq_decoded_lane_bytes: None,
    };
    let error = attempt
        .publish(
            &transfer,
            vec![cached],
            &admission,
            &rnaa_runtime::metrics::Measurement::start(),
            &fence,
        )
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "{error:#}"
    );
    assert!(
        db.generation_head(OutputGroup::Download, &run.run_accession)?
            .is_none()
    );
    assert!(
        db.list_artifacts_for_run(Some(&run.run_accession))?
            .is_empty()
    );
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn forever_service_retries_storage_refusal_after_its_idle_wait() -> Result<()> {
    use crate::http_transfer::tests::serve_download;
    use rnaa_storage::resources::ResourcePool;

    let (root, db) = setup()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let retained = paths.raw_dir.join("retained.bin");
    fs::write(&retained, b"retained")?;
    let mut config = ProjectConfig::default();
    config.storage.max_active_size = "1B".into();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.wait_seconds = 1;
    config.resources.disk_headroom_mb = 64;
    config.download.retries = 0;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    db.set_run_state("FOREIGN", RunState::New, None)?;
    let body = b"@read\nACGT\n+\nIIII\n";
    let (url, origin) = serve_download(body);
    let mut run = db.get_run("OWN")?.context("missing download fixture")?;
    run.remote_files = vec![RemoteFile {
        url,
        basename: "reads.fastq".into(),
        md5: None,
        bytes: Some(body.len() as u64),
        kind: RemoteFileKind::Fastq,
    }];
    db.upsert_run(&run)?;

    let observed = db.clone();
    let pool = ResourcePool::open(Path::new(&config.resources.pool_root))?;
    let control = Control::default().with_test_wait(move |control, delay| {
        assert_eq!(delay, Duration::from_secs(30));
        assert!(pool.snapshot()?.reservations.is_empty());
        let attempt = observed
            .latest_run_job("OWN")?
            .context("no download attempt")?;
        if attempt.state == "FAILED" {
            let events = observed.list_events(20)?;
            assert!(
                events
                    .iter()
                    .any(|event| event.message == "waiting for active storage capacity")
            );
            assert!(
                events
                    .iter()
                    .all(|event| event.message != "download started")
            );
            fs::remove_file(&retained)?;
        } else {
            assert_eq!(attempt.state, "SUCCEEDED");
            control.stop()?;
        }
        Ok(())
    });
    config.download.concurrency = 1;
    let result = run_worker_controlled(db.clone(), paths, config, true, &control);
    assert!(result.unwrap_err().is::<control::Stopped>());
    origin.join().unwrap();
    let attempts = db.list_job_attempts(10)?;
    let states: Vec<_> = attempts
        .iter()
        .map(|attempt| attempt.state.as_str())
        .collect();
    assert_eq!(states, ["SUCCEEDED", "FAILED"]);
    assert!(db.verify_generation(OutputGroup::Download, "OWN")?);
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
    let (ready, started) = mpsc::channel();
    spawn_waiting_worker(
        &mut batch,
        control,
        db.clone(),
        ready,
        ended.clone(),
        "sibling shutdown",
    )?;
    let attempt = started.recv_timeout(Duration::from_secs(5))?;
    let start = Instant::now();
    panic_tx.send(())?;
    assert!(batch.finish().unwrap_err().is::<control::WorkerPanicked>());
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
        spawn_waiting_worker(
            &mut batch,
            control,
            db.clone(),
            ready,
            ended.clone(),
            "batch abandoned",
        )?;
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
    let mut next = claim(&db, "OWN", RunState::DownloadFailed)?;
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
    let (enter_wait, enter) = mpsc::channel();
    let (waiting, pending) = mpsc::channel();
    let worker = thread::spawn(move || -> Result<String> {
        let mut lease = claim(&worker_db, "OWN", RunState::Resolved)?;
        let _registration = worker_control.register(&worker_db, &lease)?;
        ready.send(lease.attempt_id().to_owned())?;
        enter.recv_timeout(Duration::from_secs(10))?;
        rnaa_runtime::test_wait::observe("download durable cancellation", waiting);
        assert!(worker_control.wait(Duration::from_secs(30)).is_err());
        assert!(
            worker_db
                .job_attempt(lease.attempt_id())?
                .unwrap()
                .cancel_requested
        );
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
            unlock.recv_timeout(Duration::from_secs(10))?;
            Ok(())
        })
    });
    lock_ready.recv_timeout(Duration::from_secs(5))?;
    let stopping = control.clone();
    let (cancelling, cancel_started) = mpsc::channel();
    let stopper = thread::spawn(move || {
        rnaa_runtime::test_wait::observe("download cancellation started", cancelling);
        stopping.stop()
    });
    cancel_started.recv_timeout(Duration::from_secs(5))?;
    enter_wait.send(())?;
    let reached = pending.recv_timeout(Duration::from_secs(5));
    release.send(())?;
    blocker.join().unwrap()?;
    stopper.join().unwrap()?;
    let finished = worker.join().unwrap()?;
    reached?;
    assert_eq!(finished, attempt);
    assert_eq!(db.job_attempt(&attempt)?.unwrap().state, "CANCELLED");
    Ok(())
}
