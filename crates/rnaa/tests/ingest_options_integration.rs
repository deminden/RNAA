//! Rejected overrides must not become saved policy or execute recovery/cleanup.
use crate::support::commands;
use crate::support::project::configure_project;
use crate::support::recovery_fixture as fixture;
use commands::{assert_failure_condition, root_command, success};
use fixture::{head, setup};
use rnaa_storage::{
    CleanupMode, CleanupWhen, Database, ProjectConfig, ProjectPaths, RunState, error::Condition,
    generations::OutputGroup,
};
use std::{fs, path::Path};

fn catalog(db: &Database) -> serde_json::Value {
    serde_json::json!({
        "config": db.project().unwrap().config_json,
        "runs": db.list_runs().unwrap(),
        "jobs": db.list_job_attempts(1000).unwrap(),
        "events": db.list_events(1000).unwrap(),
        "artifacts": db.list_artifacts().unwrap(),
        "trash": db.file_trash_status().unwrap(),
        "counts": db.generation_head(OutputGroup::Quant, "RUN1").unwrap(),
        "preprocess": db.generation_head(OutputGroup::Preprocess, "RUN1").unwrap(),
    })
}

enum Rejection {
    Argument,
    Configuration,
}
use Rejection::{Argument, Configuration};

fn reject_without_effects(cases: &[(&[&str], &[&str], Rejection)]) {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root, None, "both");
    configure_project(&paths, &db, |config| {
        config.quant.cleanup = CleanupMode::Fastq;
        config.quant.cleanup_on = CleanupWhen::Always;
    });
    // A genuinely abandoned legacy state is recoverable by a valid command.
    // An invalid request must not start that recovery at all.
    let mut interrupted = db.get_run("RUN1").unwrap().unwrap();
    interrupted.run_accession = "RUN2".into();
    interrupted.sample_accession = Some("BIO2".into());
    interrupted.state = RunState::Downloading;
    interrupted.remote_files.clear();
    db.upsert_run(&interrupted).unwrap();
    let before = catalog(&db);
    let saved = fs::read(&paths.config_path).unwrap();
    let payloads = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .map(|artifact| {
            let bytes = fs::read(&artifact.path).unwrap();
            (artifact.path, bytes)
        })
        .collect::<Vec<_>>();
    assert!(payloads.iter().any(|(path, _)| path.ends_with("fastq")));
    let metrics = temp.path().join("rejected.json");
    for (prefix, overrides, expected) in cases {
        let args = [*prefix, *overrides].concat();
        let output = root_command(root)
            .arg("--metrics-json")
            .arg(&metrics)
            .args(&args)
            .output()
            .unwrap();
        match expected {
            Argument => {
                assert_eq!(
                    output.status.code(),
                    Some(2),
                    "{args:?}: {}",
                    String::from_utf8_lossy(&output.stderr)
                );
                assert!(!metrics.exists(), "{args:?} reached command dispatch");
            }
            Configuration => {
                assert_failure_condition(output.status, &metrics, Condition::InvalidConfiguration);
                fs::remove_file(&metrics).unwrap();
            }
        }
        assert!(
            fs::read(&paths.config_path).unwrap() == saved,
            "{args:?} changed settings"
        );
        assert!(catalog(&db) == before, "{args:?} mutated the catalog");
        for (path, bytes) in &payloads {
            assert_eq!(
                fs::read(path).unwrap(),
                *bytes,
                "{args:?} moved/changed {path}"
            );
        }
    }
}

#[test]
fn invalid_quant_overrides_preserve_settings_recovery_state_and_retained_reads() {
    let fragment = &["quant", "--single-fragment-length", "180"];
    let threads = &["quant", "--threads", "2"];
    reject_without_effects(&[
        (fragment, &["--threads", "0"], Configuration),
        (fragment, &["--worker-budget", "0"], Configuration),
        (fragment, &["--engine", "kallistors"], Argument),
        (threads, &["--preprocess-threads", "0"], Configuration),
        (threads, &["--fastq-retention", "wrong"], Argument),
        (threads, &["--cleanup", "wrong"], Argument),
        (&["quant"], &["--threads", "0"], Configuration),
        (threads, &["--match-cache-mb", "0"], Configuration),
        (fragment, &["--single-fragment-sd", "NaN"], Configuration),
    ]);
}

#[test]
fn invalid_run_overrides_do_not_save_partial_policy_or_run_automatic_cleanup() {
    let cache = &["run", "--match-cache-mb", "32"];
    reject_without_effects(&[
        (cache, &["--worker-budget", "0"], Configuration),
        (cache, &["--preprocess-threads", "0"], Configuration),
        (cache, &["--fastq-retention", "wrong"], Argument),
        (cache, &["--storage-limit", "badsize"], Configuration),
        (cache, &["--min-success-fraction", "1.1"], Configuration),
        (
            &["run", "--storage-limit", "1GB"],
            &["--worker-budget", "0"],
            Configuration,
        ),
    ]);
}

#[test]
fn invalid_download_overrides_leave_settings_and_abandoned_work_untouched() {
    let limit = &["download", "--storage-limit", "1GB"];
    reject_without_effects(&[
        (limit, &["--concurrency", "0"], Configuration),
        (
            &["download", "--storage-limit", "badsize"],
            &["--concurrency", "1"],
            Configuration,
        ),
        (
            &["download", "--prefer", "sra"],
            &["--concurrency", "0"],
            Configuration,
        ),
        (limit, &["--prefer", "wrong"], Argument),
    ]);
}

fn catalog_config(db: &Database) -> ProjectConfig {
    serde_json::from_str(&db.project().unwrap().config_json).unwrap()
}

fn add_config_comment(paths: &ProjectPaths) -> Vec<u8> {
    let mut original = fs::read(&paths.config_path).unwrap();
    original.extend(b"\n# Project settings are edited by the project owner.\n");
    fs::write(&paths.config_path, &original).unwrap();
    original
}

#[test]
fn init_adopts_existing_project_configuration_bytes() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let paths = ProjectPaths::new(root);
    let before = b"# My project\n[project]\nname = 'local fixture'\nschema_version = 1\n";
    fs::write(&paths.config_path, before).unwrap();
    success(root, &["init"]);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let db = Database::open(root).unwrap();
    assert_eq!(catalog_config(&db).project.name, "local fixture");
}

const KEEP_WITHOUT_CLEANUP: [&str; 8] = [
    "--fastq-retention",
    "both",
    "--cleanup",
    "none",
    "--cleanup-on",
    "never",
    "--trash-days",
    "0",
];

#[test]
fn valid_quant_overrides_are_recorded_and_reset_on_the_next_invocation() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root, None, "both");
    let before = add_config_comment(&paths);
    let old = head(&db, OutputGroup::Quant);
    let mut args = vec![
        "quant",
        "--single-fragment-length",
        "180",
        "--threads",
        "1",
        "--preprocess-threads",
        "1",
        "--workers",
        "0",
        "--match-cache-mb",
        "32",
        "--preprocess-max-mb",
        "0",
    ];
    args.extend(KEEP_WITHOUT_CLEANUP);
    success(root, &args);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let config = catalog_config(&db);
    assert_eq!(config.quant.single_fragment_length, 180.0);
    assert_eq!(config.quant.threads, 1);
    assert_eq!(config.quant.preprocess_threads, 1);
    assert_eq!(config.quant.workers, 0);
    assert_eq!(config.quant.match_cache_mb, 32);
    assert_eq!(config.quant.preprocess_max_input_mb, 0);
    assert_eq!(config.quant.cleanup, CleanupMode::None);
    assert_eq!(config.quant.cleanup_on, CleanupWhen::Never);
    assert_eq!(config.quant.trash_days, 0);
    assert_ne!(head(&db, OutputGroup::Quant), old);
    assert!(db.verify_generation_head(&old).unwrap());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), old);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
}

#[test]
fn valid_run_overrides_are_recorded_before_execution() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    success(root, &["init"]);
    let paths = ProjectPaths::new(root);
    let before = add_config_comment(&paths);
    // A valid request may still fail during execution. Missing resolver inputs
    // give a deterministic offline boundary after policy acceptance.
    let mut args = vec![
        "run",
        "--storage-limit",
        "1GB",
        "--worker-budget",
        "1",
        "--preprocess-threads",
        "1",
        "--match-cache-mb",
        "32",
    ];
    args.extend(KEEP_WITHOUT_CLEANUP);
    commands::fails_with_condition(root, &args, rnaa_storage::error::Condition::InvalidInput);
    let db = Database::open(root).unwrap();
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let config = catalog_config(&db);
    assert_eq!(config.storage.max_active_size, "1GB");
    assert_eq!(config.quant.worker_budget, 1);
    assert_eq!(config.quant.preprocess_threads, 1);
    assert_eq!(config.quant.match_cache_mb, 32);
    assert_eq!(config.quant.cleanup_on, CleanupWhen::Never);
    assert_eq!(config.quant.trash_days, 0);
}

#[test]
fn download_overrides_preserve_the_file_and_reset_on_the_next_invocation() {
    let temp = tempfile::tempdir().unwrap();
    let root: &Path = temp.path();
    success(root, &["init"]);
    let paths = ProjectPaths::new(root);
    let before = add_config_comment(&paths);
    success(root, &["download", "--prefer", "sra", "--concurrency", "1"]);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let db = Database::open(root).unwrap();
    let effective = catalog_config(&db);
    assert_eq!(
        effective.download.prefer,
        rnaa_storage::config::DownloadPreference::Sra
    );
    assert_eq!(effective.download.concurrency, 1);
    success(
        root,
        &[
            "download",
            "--storage-limit",
            "1GB",
            "--prefer",
            "fastq",
            "--concurrency",
            "1",
        ],
    );
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let config = catalog_config(&db);
    assert_eq!(config.storage.max_active_size, "1GB");
    assert_eq!(
        config.download.prefer,
        rnaa_storage::config::DownloadPreference::Fastq
    );
    assert_eq!(config.download.concurrency, 1);
    success(root, &["download"]);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let base = ProjectConfig::load(&paths.config_path).unwrap();
    assert_eq!(
        serde_json::to_value(catalog_config(&db)).unwrap(),
        serde_json::to_value(base).unwrap()
    );
}
