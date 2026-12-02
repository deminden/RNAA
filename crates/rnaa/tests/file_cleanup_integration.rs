//! Native input cleanup, count reuse, expiration and recovery through public commands.
use crate::support::catalog::{annotated_run, run_state};
use crate::support::commands;
use crate::support::http::assert_complete_request;
use crate::support::project::temporary_project;
use crate::support::project::{artifact_record, configure_project};
use crate::support::recovery_fixture as fixture;
use crate::support::worker::{ObservedWorker, Worker};
use commands::{
    clean_inputs, fails_with_condition, purge_expired_files, success, trash_inputs_now,
};
use fixture::{head, setup};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, CleanupMode, Database, ProjectPaths, error::Condition,
    generations::OutputGroup,
};
use serde_json::Value;
use std::{fs, path::Path, time::Duration};

fn files(root: &Path, args: &[&str]) -> Value {
    commands::json_output(root, &[&["storage", "files"][..], args].concat())
}

fn entries(report: &Value) -> &[Value] {
    report["entries"].as_array().unwrap()
}

fn restore(root: &Path, entry: &Value) -> Value {
    files(root, &["restore", entry["trash_id"].as_str().unwrap()])
}

fn fastqs(db: &Database) -> Vec<ArtifactRecord> {
    db.list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .filter(|record| {
            matches!(
                record.kind,
                ArtifactKind::FastqSingle | ArtifactKind::FastqTrimmedSingle
            )
        })
        .collect()
}

#[test]
fn recovery_origin_waits_for_http_headers_and_counts_requests_instead_of_connections() {
    let (progress, received) = std::sync::mpsc::channel();
    let source = fixture::Source::with_request_progress(Some(progress));
    assert_complete_request(
        &source.url,
        "/RUN1.fastq",
        received,
        || source.request_count(),
        &fixture::reads(),
    );
}
#[test]
fn preview_trash_restore_and_purge_preserve_counts_and_end_absence_authorization() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    let pre = head(&db, OutputGroup::Preprocess);
    let reads = fastqs(&db);
    assert_eq!(reads.len(), 2);
    let preview = clean_inputs(root, "fastq", &["--trash-days", "0"]);
    assert!(preview.get("schema_version").is_none());
    assert_eq!(entries(&preview).len(), 2);
    assert!(reads.iter().all(|record| Path::new(&record.path).exists()));
    assert!(db.retained_inputs("RUN1").unwrap().is_empty());
    let trashed = trash_inputs_now(root, "fastq");
    assert!(
        entries(&trashed)
            .iter()
            .all(|row| row["state"] == "TRASHED")
    );
    assert!(fastqs(&db).is_empty());
    assert!(reads.iter().all(|record| !Path::new(&record.path).exists()));
    assert_eq!(db.retained_inputs("RUN1").unwrap().len(), 2);
    assert!(db.verify_generation_head(&pre).unwrap());
    assert!(db.verify_generation_head(&counts).unwrap());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    let restored = restore(root, &entries(&trashed)[0]);
    assert_eq!(restored["restored"].as_array().unwrap().len(), 2);
    assert_eq!(fastqs(&db).len(), 2);
    assert!(db.retained_inputs("RUN1").unwrap().is_empty());
    // Restoring ends the absence permission: an unrelated loss is damage again.
    let trimmed = reads
        .iter()
        .find(|row| row.kind == ArtifactKind::FastqTrimmedSingle)
        .unwrap();
    let body = fs::read(&trimmed.path).unwrap();
    fs::remove_file(&trimmed.path).unwrap();
    assert!(!db.verify_generation_head(&pre).unwrap());
    fs::write(&trimmed.path, body).unwrap();
    trash_inputs_now(root, "fastq");
    purge_expired_files(root, 2);
    assert!(db.verify_generation_head(&pre).unwrap());
    assert!(db.verify_generation_head(&counts).unwrap());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
}

#[test]
fn changed_count_policy_restores_trashed_originals_without_a_download_source() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    let old = head(&db, OutputGroup::Quant);
    let reads = fastqs(&db);
    clean_inputs(root, "fastq", &["--apply"]);
    success(root, &["quant", "--single-fragment-length", "180"]);
    assert_ne!(head(&db, OutputGroup::Quant), old);
    assert_eq!(fastqs(&db).len(), 2);
    assert!(reads.iter().all(|record| Path::new(&record.path).exists()));
}

#[test]
fn automatic_cleanup_schedule_and_reversible_retention_precedence_are_effective() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    success(
        root,
        &["quant", "--cleanup", "fastq", "--cleanup-on", "never"],
    );
    assert_eq!(fastqs(&db).len(), 2);
    success(
        root,
        &[
            "quant",
            "--cleanup",
            "fastq",
            "--cleanup-on",
            "success",
            "--fastq-retention",
            "none",
        ],
    );
    assert!(fastqs(&db).is_empty());
    let status = files(root, &["status"]);
    assert_eq!(entries(&status).len(), 2);
    restore(root, &entries(&status)[0]);
    assert_eq!(fastqs(&db).len(), 2);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
}

#[test]
fn unused_project_archive_cleanup_is_separate_and_restore_rejects_collisions() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    let archive = root.join("raw/RUN1/RUN1.sra");
    fs::write(&archive, b"archive").unwrap();
    db.record_artifact(&artifact_record(
        db.project_id(),
        Some("RUN1"),
        ArtifactKind::Sra,
        &archive,
    ))
    .unwrap();
    let report = clean_inputs(root, "sra", &["--apply"]);
    assert_eq!(fastqs(&db).len(), 2);
    assert!(!archive.exists());
    fs::write(&archive, b"collision").unwrap();
    let id = report["entries"][0]["trash_id"].as_str().unwrap();
    fails_with_condition(
        root,
        &["storage", "files", "restore", id],
        Condition::InputChanged,
    );
    assert_eq!(fs::read(&archive).unwrap(), b"collision");
    fs::remove_file(&archive).unwrap();
    // The durable RESTORING intent is resumed before the requested operation.
    let retried = files(root, &["restore", id]);
    assert_eq!(retried["already_restored"], true);
    assert_eq!(fs::read(&archive).unwrap(), b"archive");
    crate::support::catalog::assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
}

#[test]
fn changed_source_registration_restores_physical_data_without_selecting_stale_inputs() {
    let (temp, _source, _, db) = fixture::remote_project("both");
    let root = temp.path();
    let reads = fastqs(&db);
    let report = clean_inputs(root, "fastq", &["--apply"]);
    let mut run = annotated_run(&db, "RUN1");
    run.remote_files[0].url.push_str("?new_source");
    db.upsert_run(&run).unwrap();
    assert!(
        !db.can_restore_run_inputs("RUN1", CleanupMode::Fastq)
            .unwrap()
    );
    restore(root, &entries(&report)[0]);
    assert!(reads.iter().all(|record| Path::new(&record.path).exists()));
    assert!(fastqs(&db).is_empty());
}

#[test]
fn always_cleanup_preserves_the_processing_error_and_success_schedule_holds_on_failure() {
    let (temp, paths, db) = fixture::local_project("both");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    configure_project(&paths, &db, |config| {
        config.quant.cleanup = rnaa_storage::CleanupMode::Fastq;
        config.quant.cleanup_on = rnaa_storage::CleanupWhen::Success;
        config.refs.custom_cdna = root.join("unavailable.fa").display().to_string();
    });
    fails_with_condition(root, &["quant"], Condition::InvalidConfiguration);
    assert_eq!(fastqs(&db).len(), 2);
    configure_project(&paths, &db, |config| {
        config.quant.cleanup_on = rnaa_storage::CleanupWhen::Always
    });
    fails_with_condition(root, &["quant"], Condition::InvalidConfiguration);
    assert!(fastqs(&db).is_empty());
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert_eq!(entries(&files(root, &["status"])).len(), 2);
}

#[test]
fn historical_count_binding_cleanup_retains_new_input_evidence_without_rewriting_old_history() {
    let (temp, _source, _, db) = fixture::remote_project("both");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    trash_inputs_now(root, "fastq");
    files(root, &["gc", "--apply", "--purge-expired"]);
    success(root, &["quant", "--single-fragment-length", "180"]);
    let new_reads = fastqs(&db);
    assert_eq!(new_reads.len(), 2);
    success(root, &["quant", "--single-fragment-length", "200"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert!(
        db.generation_input_binding(OutputGroup::Quant, "RUN1")
            .unwrap()
            .is_some()
    );
    let report = clean_inputs(root, "fastq", &["--apply"]);
    let fresh = entries(&report)
        .iter()
        .find(|row| row["action"] == "trash")
        .unwrap();
    assert!(db.verify_generation_head(&counts).unwrap());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    restore(root, fresh);
    assert!(new_reads.iter().all(|row| Path::new(&row.path).exists()));
    assert_eq!(fastqs(&db).len(), 2);
    success(root, &["storage", "generations", "gc"]);
}

fn download_queue(root: &Path, source: &fixture::Source) -> (ProjectPaths, Database) {
    let (paths, db) = setup(root, Some(source), "both");
    let mut run = annotated_run(&db, "RUN1");
    run.run_accession = "RUN2".into();
    run.state = rnaa_storage::RunState::Resolved;
    for file in &mut run.remote_files {
        file.url = file.url.replace("RUN1", "RUN2");
        file.basename = file.basename.replace("RUN1", "RUN2");
    }
    db.upsert_run(&run).unwrap();
    (paths, db)
}

#[test]
fn finished_download_queue_exits_when_the_last_file_crosses_the_storage_threshold() {
    let source = fixture::Source::new();
    let (temp, paths, db) = temporary_project(|root| download_queue(root, &source));
    let root = temp.path();
    let directories = [
        "raw",
        "quant",
        "de",
        "corr",
        "refs",
        "metadata",
        ".rnaa_support",
        ".rnaa_generations",
        ".rnaa_transfers",
    ];
    let usage = || {
        directories
            .iter()
            .map(|name| rnaa_storage::util::dir_size(&root.join(name)))
            .sum::<u64>()
    };
    let limit = usage() + 1024;
    configure_project(&paths, &db, |config| {
        config.storage.max_active_size = format!("{limit}B")
    });
    let mut child = Worker::record(
        root,
        crate::support::commands::root_command(root).args(["download", "--concurrency", "1"]),
    );
    assert!(
        child
            .wait_exit("finished queue stalled at its storage threshold")
            .success(),
        "{}",
        fs::read_to_string(root.join("worker.stderr")).unwrap()
    );
    assert!(usage() > limit);
    assert_eq!(run_state(&db, "RUN2"), rnaa_storage::RunState::Verified);
}

#[test]
fn idle_forever_downloader_releases_project_pins_so_completed_run_cleanup_can_proceed() {
    let source = fixture::Source::new();
    let (temp, _, db) = temporary_project(|root| download_queue(root, &source));
    let root = temp.path();
    let mut child = ObservedWorker::start(
        root,
        "idle-download",
        crate::support::commands::root_command(root)
            .args(["download", "--concurrency", "1", "--forever"])
            .env("RUST_LOG", "info,rnaa_ingest::download::worker=debug"),
        &[&["download batch joined"]],
    );
    child.wait(
        Duration::from_secs(15),
        "joining the background download batch",
    );
    assert_eq!(run_state(&db, "RUN2"), rnaa_storage::RunState::Verified);
    clean_inputs(root, "fastq", &["--run", "RUN1", "--apply"]);
    assert!(fastqs(&db).is_empty());
    child.process.assert_running("background downloader exited");
    assert!(
        db.list_artifacts_for_run(Some("RUN2"))
            .unwrap()
            .iter()
            .any(|row| row.kind == ArtifactKind::FastqSingle && Path::new(&row.path).is_file())
    );
}
