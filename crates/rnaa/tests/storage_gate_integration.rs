//! Owned, finite active-size waits without HTTP or mutation of retained results.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::{assert_run_failure_conditions, run_state};
use crate::support::commands;
use crate::support::download as download_support;
use crate::support::project::configure_project;
use crate::support::recovery_fixture as recovery;
use crate::support::worker::assert_no_reservations;
use commands::{command, success};
use download_support::{Server, choose, download, head};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RunState, error::Condition, generations::OutputGroup,
    resources::ResourcePool,
};
use std::{fs, path::Path, process::Command, sync::atomic::Ordering, time::Duration};

use crate::support::worker::{ObservedWorker, Worker};

fn worker_command(root: &Path, args: &[&str]) -> Command {
    let mut command = commands::root_command(root);
    command
        .arg("--metrics-json")
        .arg(root.join("worker.metrics.json"))
        .args(args);
    command
}

fn spawn(root: &Path, args: &[&str]) -> Worker {
    Worker::record(root, &mut worker_command(root, args))
}

fn finish(worker: &mut Worker, root: &Path) -> std::process::ExitStatus {
    worker.wait_exit_with(Duration::from_secs(15), || {
        fs::read_to_string(root.join("worker.stderr")).unwrap()
    })
}

fn policy(paths: &ProjectPaths, db: &Database, limit: &str, wait: u64) -> ResourcePool {
    let pool = paths.root.join("resources");
    configure_project(paths, db, |config| {
        config.storage.max_active_size = limit.into();
        config.resources = crate::support::worker::test_resources(&pool, 1, 256, wait);
    });
    ResourcePool::open(&pool).unwrap()
}
fn blocker(paths: &ProjectPaths) -> std::path::PathBuf {
    let path = paths.raw_dir.join("retained.bin");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, b"retained").unwrap();
    path
}
fn waiting(root: &Path, db: &Database) -> (Worker, String) {
    let worker = ObservedWorker::start(
        root,
        "worker",
        &mut worker_command(root, &["download", "--concurrency", "1"]),
        &[&["waiting for active storage capacity"]],
    );
    worker.wait(Duration::from_secs(10), "owned storage wait");
    let attempt = db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.state, "RUNNING");
    (worker.process, attempt.attempt_id)
}

#[test]
fn finite_storage_refusal_records_failure_without_http_and_empty_queue_never_waits() {
    let server = Server::new();
    let (temp, paths, db) = download_support::temporary_project();
    let root = temp.path();
    let retained = blocker(&paths);
    let pool = policy(&paths, &db, "1B", 1);
    assert!(command(root, &["download"]).status.success()); // Full storage cannot hold an empty queue.
    download_support::select_first(root, &db, &server);
    let mut worker = spawn(root, &["download", "--concurrency", "1"]);
    commands::assert_failure_condition(
        finish(&mut worker, root),
        &root.join("worker.metrics.json"),
        Condition::ResourceRefused,
    );
    assert_eq!(server.count("GET"), 0);
    assert_eq!(fs::read(retained).unwrap(), b"retained");
    let run = db.get_run("RUN1").unwrap().unwrap();
    assert_eq!(run.state, RunState::DownloadFailed);
    assert!(run.last_error.is_some());
    assert_eq!(db.latest_run_job("RUN1").unwrap().unwrap().state, "FAILED");
    assert_no_generation(&db, OutputGroup::Download, "RUN1");
    assert_no_reservations(&pool);
}

#[test]
fn owned_storage_wait_can_be_cancelled_or_unblocked_without_holding_capacity() {
    for cancel in [true, false] {
        let server = Server::new();
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let (paths, db) = download_support::setup_selected(root, &server);
        let retained = blocker(&paths);
        let pool = policy(&paths, &db, "1B", 10);
        let (mut worker, attempt) = waiting(root, &db);
        assert_eq!(run_state(&db, "RUN1"), RunState::Downloading);
        assert_eq!(server.count("GET"), 0);
        // The next usage scan can begin before this snapshot.
        assert!(
            pool.snapshot()
                .unwrap()
                .reservations
                .iter()
                .all(|claim| claim.owner.stage == "download.storage-inspect")
        );
        if cancel {
            assert!(db.cancel_job(&attempt).unwrap());
        } else {
            fs::remove_file(&retained).unwrap();
        }
        assert_eq!(finish(&mut worker, root).success(), !cancel);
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
        assert_no_reservations(&pool);
    }
}

#[test]
fn full_storage_does_not_block_verified_history_reuse_or_replace_the_old_head() {
    let server = Server::new();
    let (temp, paths, db) = download_support::temporary_project();
    let root = temp.path();
    let a = server.remote(root, "/a.fastq", "reads.fastq", true);
    let b = server.remote(root, "/b.fastq", "reads.fastq", true);
    choose(&db, vec![a.clone()]);
    download(root);
    let old = head(&db);
    let sealed = fs::read(old.payload_path.parent().unwrap().join("seal.json")).unwrap();
    choose(&db, vec![b]);
    let pool = policy(&paths, &db, "1B", 1);
    let mut worker = spawn(root, &["download"]);
    commands::assert_failure_condition(
        finish(&mut worker, root),
        &root.join("worker.metrics.json"),
        Condition::ResourceRefused,
    );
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
    assert_no_reservations(&pool);
}

#[test]
fn pruned_quant_recovery_respects_storage_limit_and_retry_preserves_old_counts() {
    let server = recovery::Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = recovery::setup(root, Some(&server), "none");
    let counts = recovery::head(&db, OutputGroup::Quant);
    let gets = server.request_count();
    let last_event = db.list_events(1).unwrap()[0].id;
    let pool = policy(&paths, &db, "1B", 1);
    let mut worker = spawn(root, &["quant", "--single-fragment-length", "180"]);
    assert!(!finish(&mut worker, root).success());
    assert_eq!(recovery::head(&db, OutputGroup::Quant), counts);
    assert!(db.verify_generation_head(&counts).unwrap());
    server.assert_requests(gets, &db);
    assert_run_failure_conditions(
        &db,
        last_event,
        "recovery",
        &["RUN1"],
        Condition::ResourceRefused,
    );
    assert_no_reservations(&pool);
    policy(&paths, &db, "1GB", 10);
    success(root, &["quant", "--single-fragment-length", "180"]);
    assert_ne!(recovery::head(&db, OutputGroup::Quant), counts);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert_no_reservations(&pool);
}

#[test]
fn source_changes_during_storage_wait_are_refused_before_http() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = download_support::setup_selected(root, &server);
    let retained = blocker(&paths);
    let pool = policy(&paths, &db, "1B", 10);
    let (mut worker, _) = waiting(root, &db);
    choose(
        &db,
        vec![server.remote(root, "/b.fastq", "reads.fastq", true)],
    );
    fs::remove_file(retained).unwrap();
    commands::assert_failure_condition(
        finish(&mut worker, root),
        &root.join("worker.metrics.json"),
        Condition::InputChanged,
    );
    assert_eq!(server.count("GET"), 0);
    assert_eq!(db.latest_run_job("RUN1").unwrap().unwrap().state, "FAILED");
    assert_no_generation(&db, OutputGroup::Download, "RUN1");
    assert_no_reservations(&pool);
    download(root);
    assert_eq!(server.count("GET"), 1);
    assert!(db.verify_generation_head(&head(&db)).unwrap());
}

#[test]
fn inspection_capacity_wait_shares_the_storage_deadline_without_starting_http() {
    let server = Server::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = download_support::setup_selected(root, &server);
    let pool = policy(&paths, &db, "1GB", 1);
    let config = ProjectConfig::load(&paths.config_path).unwrap();
    let held = crate::support::worker::block_single_cpu(&pool, &config, root);
    let mut worker = spawn(root, &["download"]);
    commands::assert_failure_condition(
        finish(&mut worker, root),
        &root.join("worker.metrics.json"),
        Condition::ResourceRefused,
    );
    let log = fs::read_to_string(paths.logs_dir.join("download.log")).unwrap();
    assert!(
        log.contains("download.storage-inspect")
            && log.contains("waiting for shared resource capacity")
    );
    assert_eq!(server.count("GET"), 0);
    assert!(
        db.list_events(100)
            .unwrap()
            .iter()
            .all(|event| event.message != "waiting for active storage capacity")
    );
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    drop(held);
    assert_no_reservations(&pool);
}
