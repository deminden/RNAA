//! Rejected overrides must not become saved policy or execute recovery/cleanup.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/recovery_fixture.rs"]
mod fixture;
use commands::{command, success};
use fixture::{head, setup};
use rnaa_core::{
    CleanupMode, CleanupWhen, Database, ProjectConfig, ProjectPaths, RunState,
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

fn reject_without_effects(cases: &[(&[&str], &str)]) {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root, None, "both");
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.quant.cleanup = CleanupMode::Fastq;
    config.quant.cleanup_on = CleanupWhen::Always;
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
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
    for (args, expected) in cases {
        let output = command(root, args);
        let error = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "{args:?} succeeded");
        assert!(error.contains(expected), "{args:?}: {error}");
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
    reject_without_effects(&[
        (
            &["quant", "--single-fragment-length", "180", "--threads", "0"],
            "--threads",
        ),
        (
            &[
                "quant",
                "--single-fragment-length",
                "180",
                "--worker-budget",
                "0",
            ],
            "--worker-budget",
        ),
        (
            &[
                "quant",
                "--single-fragment-length",
                "180",
                "--engine",
                "other",
            ],
            "unsupported quant engine",
        ),
        (
            &["quant", "--threads", "2", "--preprocess-threads", "0"],
            "--preprocess-threads",
        ),
        (
            &["quant", "--threads", "2", "--fastq-retention", "wrong"],
            "retention",
        ),
        (
            &["quant", "--threads", "2", "--cleanup", "wrong"],
            "cleanup",
        ),
        (&["quant", "--threads", "0"], "--threads"),
        (
            &["quant", "--threads", "2", "--match-cache-mb", "0"],
            "match_cache_mb",
        ),
        (
            &[
                "quant",
                "--single-fragment-length",
                "180",
                "--single-fragment-sd",
                "NaN",
            ],
            "single_fragment_sd",
        ),
    ]);
}

#[test]
fn invalid_run_overrides_do_not_save_partial_policy_or_run_automatic_cleanup() {
    reject_without_effects(&[
        (
            &["run", "--match-cache-mb", "32", "--worker-budget", "0"],
            "--worker-budget",
        ),
        (
            &["run", "--match-cache-mb", "32", "--preprocess-threads", "0"],
            "--preprocess-threads",
        ),
        (
            &[
                "run",
                "--match-cache-mb",
                "32",
                "--fastq-retention",
                "wrong",
            ],
            "retention",
        ),
        (
            &[
                "run",
                "--match-cache-mb",
                "32",
                "--storage-limit",
                "badsize",
            ],
            "size",
        ),
        (
            &["run", "--storage-limit", "1GB", "--worker-budget", "0"],
            "--worker-budget",
        ),
    ]);
}

#[test]
fn invalid_download_overrides_leave_settings_and_abandoned_work_untouched() {
    reject_without_effects(&[
        (
            &["download", "--storage-limit", "1GB", "--concurrency", "0"],
            "concurrency",
        ),
        (
            &[
                "download",
                "--storage-limit",
                "badsize",
                "--concurrency",
                "1",
            ],
            "size",
        ),
        (
            &["download", "--prefer", "sra", "--concurrency", "0"],
            "concurrency",
        ),
        (
            &["download", "--storage-limit", "1GB", "--prefer", "wrong"],
            "preference",
        ),
    ]);
}

fn saved_config_matches_catalog(paths: &ProjectPaths, db: &Database) -> ProjectConfig {
    let config = ProjectConfig::load(&paths.config_path).unwrap();
    assert_eq!(
        serde_json::to_value(&config).unwrap(),
        serde_json::from_str::<serde_json::Value>(&db.project().unwrap().config_json).unwrap()
    );
    config
}

#[test]
fn valid_quant_overrides_save_together_and_keep_zero_auto_and_disabled_options() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root, None, "both");
    let old = head(&db, OutputGroup::Quant);
    success(
        root,
        &[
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
            "--fastq-retention",
            "both",
            "--cleanup",
            "none",
            "--cleanup-on",
            "never",
            "--trash-days",
            "0",
        ],
    );
    let config = saved_config_matches_catalog(&paths, &db);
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
}

#[test]
fn valid_run_storage_and_processing_overrides_are_saved_before_execution() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    success(root, &["init"]);
    // A valid request may still fail during execution. Missing resolver inputs
    // give a deterministic offline boundary after policy acceptance.
    let output = command(
        root,
        &[
            "run",
            "--storage-limit",
            "1GB",
            "--worker-budget",
            "1",
            "--preprocess-threads",
            "1",
            "--match-cache-mb",
            "32",
            "--fastq-retention",
            "both",
            "--cleanup",
            "none",
            "--cleanup-on",
            "never",
            "--trash-days",
            "0",
        ],
    );
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("no inputs found"));
    let paths = ProjectPaths::new(root);
    let db = Database::open(root).unwrap();
    let config = saved_config_matches_catalog(&paths, &db);
    assert_eq!(config.storage.max_active_size, "1GB");
    assert_eq!(config.quant.worker_budget, 1);
    assert_eq!(config.quant.preprocess_threads, 1);
    assert_eq!(config.quant.match_cache_mb, 32);
    assert_eq!(config.quant.cleanup_on, CleanupWhen::Never);
    assert_eq!(config.quant.trash_days, 0);
}

#[test]
fn download_overrides_keep_existing_invocation_and_storage_save_behavior() {
    let temp = tempfile::tempdir().unwrap();
    let root: &Path = temp.path();
    success(root, &["init"]);
    let paths = ProjectPaths::new(root);
    let before = fs::read(&paths.config_path).unwrap();
    success(root, &["download", "--prefer", "sra", "--concurrency", "1"]);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    let db = Database::open(root).unwrap();
    let effective: ProjectConfig =
        serde_json::from_str(&db.project().unwrap().config_json).unwrap();
    assert_eq!(
        effective.download.prefer,
        rnaa_core::config::DownloadPreference::Sra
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
    let config = saved_config_matches_catalog(&paths, &db);
    assert_eq!(config.storage.max_active_size, "1GB");
    assert_eq!(
        config.download.prefer,
        rnaa_core::config::DownloadPreference::Fastq
    );
    assert_eq!(config.download.concurrency, 1);
}
