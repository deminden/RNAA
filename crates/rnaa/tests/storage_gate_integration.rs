//! Owned, finite active-size waits without HTTP or mutation of retained results.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/download.rs"]
mod download_support;
#[path = "support/recovery_fixture.rs"]
mod recovery;
use commands::{command, success};
use download_support::{Server, choose, download, head, setup};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths, RunState,
    generations::OutputGroup,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
};
use std::{
    fs,
    path::Path,
    process::{Child, Command, Stdio},
    sync::atomic::Ordering,
    thread,
    time::{Duration, Instant},
};

struct Worker(Child);
impl Worker {
    fn spawn(root: &Path, args: &[&str]) -> Self {
        Self(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root)
                .args(args)
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(fs::File::create(root.join("worker.stderr")).unwrap())
                .spawn()
                .unwrap(),
        )
    }
    fn finish(&mut self, root: &Path) -> std::process::ExitStatus {
        let start = Instant::now();
        loop {
            if let Some(status) = self.0.try_wait().unwrap() {
                return status;
            }
            assert!(
                start.elapsed() < Duration::from_secs(15),
                "{}",
                fs::read_to_string(root.join("worker.stderr")).unwrap()
            );
            thread::sleep(Duration::from_millis(10));
        }
    }
}
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
fn policy(paths: &ProjectPaths, db: &Database, limit: &str, wait: u64) -> ResourcePool {
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.storage.max_active_size = limit.into();
    config.resources.wait_seconds = wait;
    config.resources.pool_root = paths.root.join("resources").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 256;
    config.resources.disk_headroom_mb = 0;
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
    ResourcePool::open(Path::new(&config.resources.pool_root)).unwrap()
}
fn blocker(paths: &ProjectPaths) -> std::path::PathBuf {
    let path = paths.raw_dir.join("retained.bin");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, b"retained").unwrap();
    path
}
fn waiting(worker: &mut Worker, db: &Database) -> String {
    let start = Instant::now();
    loop {
        if db
            .list_events(100)
            .unwrap()
            .iter()
            .any(|event| event.message == "waiting for active storage capacity")
        {
            return db.latest_run_job("RUN1").unwrap().unwrap().attempt_id;
        }
        assert!(worker.0.try_wait().unwrap().is_none());
        assert!(
            start.elapsed() < Duration::from_secs(10),
            "no owned storage wait"
        );
        thread::sleep(Duration::from_millis(10));
    }
}

#[test]
fn finite_storage_refusal_records_failure_without_http_and_empty_queue_never_waits() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    let retained = blocker(&paths);
    let pool = policy(&paths, &db, "1B", 1);
    assert!(command(root, &["download"]).status.success()); // Full storage cannot hold an empty queue.
    choose(
        &db,
        vec![server.remote(root, "/a.fastq", "reads.fastq", true)],
    );
    let mut worker = Worker::spawn(root, &["download", "--concurrency", "1"]);
    assert!(!worker.finish(root).success());
    assert!(
        fs::read_to_string(root.join("worker.stderr"))
            .unwrap()
            .contains("storage usage")
    );
    assert_eq!(server.count("GET"), 0);
    assert_eq!(fs::read(retained).unwrap(), b"retained");
    let run = db.get_run("RUN1").unwrap().unwrap();
    assert_eq!(run.state, RunState::DownloadFailed);
    let error = run.last_error.unwrap();
    assert!(
        error.contains("active storage")
            && error.contains("1 bytes")
            && error.contains("storage usage"),
        "{error}"
    );
    assert_eq!(db.latest_run_job("RUN1").unwrap().unwrap().state, "FAILED");
    assert!(
        db.generation_head(OutputGroup::Download, "RUN1")
            .unwrap()
            .is_none()
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}

#[test]
fn owned_storage_wait_can_be_cancelled_or_unblocked_without_holding_capacity() {
    for cancel in [true, false] {
        let server = Server::new();
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let (paths, db) = setup(root);
        choose(
            &db,
            vec![server.remote(root, "/a.fastq", "reads.fastq", true)],
        );
        let retained = blocker(&paths);
        let pool = policy(&paths, &db, "1B", 10);
        let mut worker = Worker::spawn(root, &["download", "--concurrency", "1"]);
        let attempt = waiting(&mut worker, &db);
        assert_eq!(
            db.get_run("RUN1").unwrap().unwrap().state,
            RunState::Downloading
        );
        assert_eq!(server.count("GET"), 0);
        // The inspection claim is short-lived. Observe its release instead of
        // assuming no scan can be running at any particular polling instant.
        let start = Instant::now();
        while !pool.snapshot().unwrap().reservations.is_empty() {
            assert!(start.elapsed() < Duration::from_secs(3));
            thread::sleep(Duration::from_millis(10));
        }
        if cancel {
            assert!(db.cancel_job(&attempt).unwrap());
        } else {
            fs::remove_file(&retained).unwrap();
        }
        assert_eq!(worker.finish(root).success(), !cancel);
        if cancel {
            assert_eq!(
                db.latest_run_job("RUN1").unwrap().unwrap().state,
                "CANCELLED"
            );
            assert_eq!(server.count("GET"), 0);
            assert_eq!(fs::read(retained).unwrap(), b"retained");
        } else {
            assert_eq!(server.count("GET"), 1);
            assert!(db.verify_generation_head(&head(&db)).unwrap());
        }
        assert!(pool.snapshot().unwrap().reservations.is_empty());
    }
}

#[test]
fn full_storage_does_not_block_verified_history_reuse_or_replace_the_old_head() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    let a = server.remote(root, "/a.fastq", "reads.fastq", true);
    let b = server.remote(root, "/b.fastq", "reads.fastq", true);
    choose(&db, vec![a.clone()]);
    download(root);
    let old = head(&db);
    let sealed = fs::read(old.payload_path.parent().unwrap().join("seal.json")).unwrap();
    choose(&db, vec![b]);
    let pool = policy(&paths, &db, "1B", 1);
    let mut worker = Worker::spawn(root, &["download"]);
    assert!(!worker.finish(root).success());
    assert_eq!(head(&db), old);
    assert_eq!(server.count("GET"), 1);
    server.offline.store(true, Ordering::SeqCst);
    server.head.store(false, Ordering::SeqCst);
    choose(&db, vec![a]);
    download(root);
    assert_eq!(head(&db), old);
    assert_eq!(server.count("GET"), 1);
    assert_eq!(
        fs::read(old.payload_path.parent().unwrap().join("seal.json")).unwrap(),
        sealed
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}

#[test]
fn pruned_quant_recovery_respects_storage_limit_and_retry_preserves_old_counts() {
    let server = recovery::Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = recovery::setup(root, Some(&server), "none");
    let counts = recovery::head(&db, OutputGroup::Quant);
    let gets = server.requests.load(Ordering::SeqCst);
    let pool = policy(&paths, &db, "1B", 1);
    let mut worker = Worker::spawn(root, &["quant", "--single-fragment-length", "180"]);
    assert!(!worker.finish(root).success());
    assert_eq!(recovery::head(&db, OutputGroup::Quant), counts);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert_eq!(server.requests.load(Ordering::SeqCst), gets);
    assert!(
        db.get_run("RUN1")
            .unwrap()
            .unwrap()
            .last_error
            .unwrap()
            .contains("active storage")
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    policy(&paths, &db, "1GB", 10);
    success(root, &["quant"]);
    assert_ne!(recovery::head(&db, OutputGroup::Quant), counts);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}

#[test]
fn source_changes_during_storage_wait_are_refused_before_http() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    choose(
        &db,
        vec![server.remote(root, "/a.fastq", "reads.fastq", true)],
    );
    let retained = blocker(&paths);
    let pool = policy(&paths, &db, "1B", 10);
    let mut worker = Worker::spawn(root, &["download"]);
    waiting(&mut worker, &db);
    choose(
        &db,
        vec![server.remote(root, "/b.fastq", "reads.fastq", true)],
    );
    fs::remove_file(retained).unwrap();
    assert!(!worker.finish(root).success());
    assert_eq!(server.count("GET"), 0);
    assert_eq!(db.latest_run_job("RUN1").unwrap().unwrap().state, "FAILED");
    assert!(
        db.generation_head(OutputGroup::Download, "RUN1")
            .unwrap()
            .is_none()
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    download(root);
    assert_eq!(server.count("GET"), 1);
    assert!(db.verify_generation_head(&head(&db)).unwrap());
}

#[test]
fn forever_service_retries_a_timed_out_storage_attempt_after_capacity_is_freed() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    choose(
        &db,
        vec![server.remote(root, "/a.fastq", "reads.fastq", true)],
    );
    let retained = blocker(&paths);
    let pool = policy(&paths, &db, "1B", 1);
    let mut worker = Worker::spawn(root, &["download", "--forever", "--concurrency", "1"]);
    let start = Instant::now();
    loop {
        if db
            .latest_run_job("RUN1")
            .unwrap()
            .is_some_and(|job| job.state == "FAILED")
        {
            break;
        }
        assert!(worker.0.try_wait().unwrap().is_none());
        assert!(start.elapsed() < Duration::from_secs(10));
        thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(server.count("GET"), 0);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    fs::remove_file(retained).unwrap();
    // Preserve the service's real 30-second retry cadence; no clock or lease edits.
    let start = Instant::now();
    loop {
        if db
            .latest_run_job("RUN1")
            .unwrap()
            .is_some_and(|job| job.state == "SUCCEEDED")
            && pool.snapshot().unwrap().reservations.is_empty()
        {
            break;
        }
        assert!(worker.0.try_wait().unwrap().is_none());
        assert!(start.elapsed() < Duration::from_secs(40));
        thread::sleep(Duration::from_millis(20));
    }
    assert_eq!(server.count("GET"), 1);
    assert_eq!(
        db.list_job_attempts(20)
            .unwrap()
            .iter()
            .filter(|job| job.stage == "download")
            .count(),
        2
    );
    assert!(db.verify_generation_head(&head(&db)).unwrap());
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
}

#[test]
fn inspection_capacity_wait_shares_the_storage_deadline_without_starting_http() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    choose(
        &db,
        vec![server.remote(root, "/a.fastq", "reads.fastq", true)],
    );
    let pool = policy(&paths, &db, "1GB", 1);
    let config = ProjectConfig::load(&paths.config_path).unwrap();
    let held = match pool
        .try_reserve(
            config.resources.limits().unwrap(),
            ReservationOwner {
                project_root: root.into(),
                attempt_id: "outside".into(),
                stage: "test.blocker".into(),
                run_accession: None,
            },
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
        )
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected contention"),
    };
    let mut worker = Worker::spawn(root, &["download"]);
    assert!(!worker.finish(root).success());
    let log = fs::read_to_string(paths.logs_dir.join("download.log")).unwrap();
    assert!(
        log.contains("download.storage-inspect")
            && log.contains("waiting for shared resource capacity")
    );
    assert_eq!(server.count("GET"), 0);
    let error = db.get_run("RUN1").unwrap().unwrap().last_error.unwrap();
    assert!(
        error.contains("active storage") && error.contains("not been fully inspected"),
        "{error}"
    );
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    drop(held);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}
