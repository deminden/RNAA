use crate::support::catalog::assert_no_generation;
use crate::support::catalog::published_paths;
use crate::support::catalog::{generation_head, run_state};
use crate::support::commands::{command, fails_with_condition, json_output, root_command, success};
use crate::support::download::Server;
use crate::support::http::{response_headers, serve_once};
use crate::support::project::edit_project_config;
use crate::support::quant::record_raw;
use crate::support::worker::CapturedWorker;
use rnaa_storage::jobs::{JobLease, JobOutcome};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RemoteFile, RemoteFileKind, RunRecord, RunState,
    error::Condition,
};
use std::fs;
use std::io::Write;
use std::path::Path;
use std::sync::mpsc;
use std::time::Duration;

const DOWNLOAD: &[&str] = &["download", "--concurrency", "1"];

fn setup(root: &Path, state: RunState, files: Vec<RemoteFile>) -> (ProjectPaths, Database) {
    let paths = ProjectPaths::new(root);
    paths.ensure_layout().unwrap();
    let mut config = ProjectConfig::default();
    config.download.retries = 0;
    config.save(&paths.config_path).unwrap();
    let db = Database::create(root, &config).unwrap();
    db.upsert_run(&RunRecord {
        remote_files: files,
        ..crate::support::project::run_record(db.project_id(), "study", "RUN1", state)
    })
    .unwrap();
    (paths, db)
}

fn assert_unpublished_download(db: &Database) {
    use rnaa_storage::generations::OutputGroup;
    assert_no_generation(db, OutputGroup::Download, "RUN1");
    assert_eq!(run_state(db, "RUN1"), RunState::DownloadFailed);
}

fn historical_raw(paths: &ProjectPaths, db: &Database) {
    let path = paths.raw_run_dir("RUN1").join("old.fastq");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, b"@old\nACGT\n+\nIIII\n").unwrap();
    record_raw(db, "RUN1", &path);
}

#[test]
fn status_preserves_a_live_worker_and_cli_cancellation_fences_its_completion() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path(), RunState::Verified, vec![]);
    historical_raw(&paths, &db);
    let mut lease = JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Quant,
        Some("RUN1"),
        &[RunState::Verified],
    )
    .unwrap()
    .unwrap();
    success(root.path(), &["status"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantRunning);
    let jobs = json_output(root.path(), &["jobs", "list", "--json"]);
    assert_eq!(jobs[0]["attempt_id"], lease.attempt_id());
    assert_eq!(jobs[0]["state"], "RUNNING");
    success(root.path(), &["jobs", "cancel", lease.attempt_id()]);
    assert!(
        lease
            .database()
            .set_run_state("RUN1", RunState::QuantDone, None)
            .is_err()
    );
    assert!(lease.finish(JobOutcome::Succeeded, None).is_err());
    drop(lease);
    assert_eq!(db.list_job_attempts(1).unwrap()[0].state, "CANCELLED");
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
}

#[test]
fn finite_download_failure_is_a_failed_command_and_a_durable_failed_attempt() {
    let root = tempfile::tempdir().unwrap();
    let (_paths, db) = setup(root.path(), RunState::Resolved, vec![]);
    fails_with_condition(root.path(), DOWNLOAD, Condition::InvalidInput);
    assert_eq!(run_state(&db, "RUN1"), RunState::DownloadFailed);
    let jobs = db.list_job_attempts(10).unwrap();
    assert_eq!(jobs.len(), 1);
    assert_eq!(jobs[0].state, "FAILED");
    assert!(jobs[0].request_sha256.is_some());
}

#[test]
fn competing_downloader_processes_and_status_share_one_download_attempt() {
    let root = tempfile::tempdir().unwrap();
    let body = b"@read\nACGT\n+\nIIII\n";
    let (arrived, request) = mpsc::channel();
    let (release, proceed) = mpsc::channel();
    let (base, server) = serve_once(move |mut stream, request| {
        assert!(request.starts_with("GET /reads.fastq "));
        arrived.send(()).unwrap();
        proceed.recv_timeout(Duration::from_secs(10)).unwrap();
        stream
            .write_all(response_headers(200, body.len(), None).as_bytes())
            .unwrap();
        stream.write_all(body).unwrap();
    });
    let (paths, db) = setup(
        root.path(),
        RunState::Resolved,
        vec![remote(&base, "/reads.fastq", body)],
    );
    historical_raw(&paths, &db);
    let first = CapturedWorker::start(root_command(root.path()).args(DOWNLOAD));
    request.recv_timeout(Duration::from_secs(10)).unwrap();
    let second = CapturedWorker::start(root_command(root.path()).args(DOWNLOAD));
    success(root.path(), &["status"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::Downloading);
    assert_eq!(db.list_job_attempts(10).unwrap().len(), 1);
    release.send(()).unwrap();
    let output = first.finish();
    assert!(
        output.status.success(),
        "{}\n{}\nattempts: {:?}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
        db.list_job_attempts(10).unwrap()
    );
    let output = second.finish();
    assert!(
        output.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    server.join().unwrap();
    let jobs = db.list_job_attempts(10).unwrap();
    assert_eq!(jobs.len(), 1);
    assert_eq!(jobs[0].state, "SUCCEEDED");
    assert_eq!(run_state(&db, "RUN1"), RunState::Verified);
    assert_eq!(
        fs::read(
            published_paths(&paths, &db)
                .raw_run_dir("RUN1")
                .join("reads.fastq")
        )
        .unwrap(),
        body
    );
}

fn remote(base: &str, path: &str, body: &[u8]) -> RemoteFile {
    RemoteFile {
        url: format!("{base}{path}"),
        basename: path.trim_start_matches('/').into(),
        bytes: Some(body.len() as u64),
        md5: None,
        kind: RemoteFileKind::Fastq,
    }
}

#[test]
fn failed_multifile_download_keeps_previous_generation_and_retry_publishes_one_complete_replacement()
 {
    use rnaa_storage::generations::OutputGroup;
    let root = tempfile::tempdir().unwrap();
    let one = b"@a\nACGT\n+\nIIII\n";
    let two = b"@b\nTGCA\n+\nIIII\n";
    let server = Server::new();
    let etag = Some("\"v1\"");
    server.origin("/old.fastq", one.to_vec(), etag, 200);
    server.origin("/one.fastq", one.to_vec(), etag, 200);
    server.origin("/two.fastq", two.to_vec(), etag, 503);
    let (paths, db) = setup(
        root.path(),
        RunState::Resolved,
        vec![server.remote(root.path(), "/old.fastq", "old.fastq", false)],
    );
    success(root.path(), DOWNLOAD);
    let previous = generation_head(&db, OutputGroup::Download, "RUN1");
    let pinned = published_paths(&paths, &db);
    let records = db.list_artifacts_for_run(Some("RUN1")).unwrap();
    let old = records
        .iter()
        .map(|record| (record.path.clone(), fs::read(&record.path).unwrap()))
        .collect::<Vec<_>>();
    let mut run = db.get_run("RUN1").unwrap().unwrap();
    run.remote_files = vec![
        server.remote(root.path(), "/one.fastq", "one.fastq", false),
        server.remote(root.path(), "/two.fastq", "two.fastq", false),
    ];
    db.upsert_run(&run).unwrap();
    let output = command(root.path(), DOWNLOAD);
    assert!(!output.status.success());
    assert_eq!(run_state(&db, "RUN1"), RunState::DownloadFailed);
    assert_eq!(
        generation_head(&db, OutputGroup::Download, "RUN1"),
        previous
    );
    assert_eq!(db.list_artifacts_for_run(Some("RUN1")).unwrap().len(), 2);
    for (path, bytes) in &old {
        assert_eq!(fs::read(path).unwrap(), *bytes);
    }
    assert!(db.verify_generation(OutputGroup::Download, "RUN1").unwrap());
    server.origin("/two.fastq", two.to_vec(), etag, 200);
    let retry = command(root.path(), DOWNLOAD);
    assert!(
        retry.status.success(),
        "{}\n{:?}\n{}",
        String::from_utf8_lossy(&retry.stderr),
        db.list_job_attempts(10).unwrap(),
        fs::read_to_string(paths.logs_dir.join("download.log")).unwrap_or_default()
    );
    server.assert_requests(&[
        "GET /old.fastq",
        "GET /one.fastq",
        "GET /two.fastq",
        "HEAD /one.fastq",
        "GET /two.fastq",
    ]);
    drop(server);
    let next = generation_head(&db, OutputGroup::Download, "RUN1");
    assert_ne!(next.generation_id, previous.generation_id);
    let current = published_paths(&paths, &db);
    assert_eq!(
        fs::read(current.raw_run_dir("RUN1").join("one.fastq")).unwrap(),
        one
    );
    assert_eq!(
        fs::read(current.raw_run_dir("RUN1").join("two.fastq")).unwrap(),
        two
    );
    assert_eq!(
        fs::read(pinned.raw_run_dir("RUN1").join("old.fastq")).unwrap(),
        one
    );
    let records = db.list_artifacts_for_run(Some("RUN1")).unwrap();
    assert_eq!(records.len(), 3);
    assert!(
        records
            .iter()
            .all(|record| Path::new(&record.path).starts_with(&next.payload_path))
    );
    assert!(db.verify_generation(OutputGroup::Download, "RUN1").unwrap());
    let attempts = db.list_job_attempts(100).unwrap();
    assert_eq!(attempts.len(), 3);
    assert_eq!(
        attempts
            .iter()
            .find(|attempt| attempt.attempt_id == next.attempt_id)
            .unwrap()
            .state,
        "SUCCEEDED"
    );
    // The listener is gone: a matching committed generation must reuse without IO.
    db.set_run_state("RUN1", RunState::DownloadFailed, None)
        .unwrap();
    success(root.path(), DOWNLOAD);
    assert_eq!(generation_head(&db, OutputGroup::Download, "RUN1"), next);
    let corrupted = current.raw_run_dir("RUN1").join("one.fastq");
    let sealed_permissions = fs::metadata(&corrupted).unwrap().permissions();
    crate::support::shared_analysis::make_writable(&corrupted);
    fs::write(&corrupted, b"@a\nTGCA\n+\nIIII\n").unwrap();
    fs::set_permissions(&corrupted, sealed_permissions).unwrap();
    let output = command(root.path(), DOWNLOAD);
    assert!(
        !output.status.success(),
        "same-size corruption cannot count as reuse"
    );
    assert_eq!(run_state(&db, "RUN1"), RunState::DownloadFailed);
    assert_eq!(generation_head(&db, OutputGroup::Download, "RUN1"), next);
    for (path, bytes) in old {
        assert_eq!(fs::read(path).unwrap(), bytes);
    }
}

fn interrupt_transfer(cancel: bool) {
    let root = tempfile::tempdir().unwrap();
    let body = b"@a\nACGT\n+\nIIII\n";
    let (started, ready) = mpsc::channel();
    let (release, resume) = mpsc::channel();
    let (base, server) = serve_once(move |mut stream, _| {
        let header = response_headers(200, body.len(), cancel.then_some("\"v1\""));
        if cancel {
            stream.write_all(header.as_bytes()).unwrap();
            stream.write_all(&body[..4]).unwrap();
        }
        started.send(()).unwrap();
        resume.recv_timeout(Duration::from_secs(10)).unwrap();
        if !cancel {
            stream.write_all(header.as_bytes()).unwrap();
            stream.write_all(body).unwrap();
        }
    });
    let (paths, db) = setup(
        root.path(),
        RunState::Resolved,
        vec![remote(&base, "/reads.fastq", body)],
    );
    if cancel {
        historical_raw(&paths, &db);
        edit_project_config(&paths, |config| config.download.read_timeout_seconds = 10);
    }
    let metrics = root.path().join("metrics.json");
    let process = CapturedWorker::start(
        root_command(root.path())
            .args(DOWNLOAD)
            .arg("--metrics-json")
            .arg(&metrics),
    );
    ready.recv_timeout(Duration::from_secs(10)).unwrap();
    if cancel {
        let attempt = db.list_job_attempts(1).unwrap().remove(0);
        success(root.path(), &["jobs", "cancel", &attempt.attempt_id]);
    } else {
        let mut run = db.get_run("RUN1").unwrap().unwrap();
        run.remote_files[0].url.push_str("?source-revision=2");
        db.upsert_run(&run).unwrap();
    }
    release.send(()).unwrap();
    let status = process.finish().status;
    server.join().unwrap();
    assert_unpublished_download(&db);
    let artifacts = db.list_artifacts_for_run(Some("RUN1")).unwrap();
    let attempt = db.list_job_attempts(1).unwrap().remove(0);
    if cancel {
        assert!(!status.success());
        assert_eq!(attempt.state, "CANCELLED");
        assert_eq!(
            fs::read(paths.raw_run_dir("RUN1").join("old.fastq")).unwrap(),
            b"@old\nACGT\n+\nIIII\n"
        );
        assert_eq!(artifacts.len(), 1);
    } else {
        crate::support::commands::assert_failure_condition(
            status,
            &metrics,
            Condition::InputChanged,
        );
        assert_eq!(attempt.state, "FAILED");
        assert!(artifacts.is_empty());
    }
}

#[test]
fn cancellation_during_an_http_body_preserves_previous_artifacts_and_never_publishes() {
    interrupt_transfer(true);
}

#[test]
fn source_metadata_changes_during_transfer_cannot_publish_a_stale_download() {
    interrupt_transfer(false);
}
