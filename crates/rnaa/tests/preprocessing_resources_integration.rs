//! Actual preprocessing uses the common pool, including failures and reuse.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::assert_verified_generation;
use crate::support::catalog::{assert_run_failure_conditions, run_state};
use crate::support::commands;
use crate::support::project::temporary_project;
use crate::support::project::{configure_project, save_config};
use crate::support::quant as quant_support;
use crate::support::worker::{
    assert_no_reservations, assert_only_reservation, block_memory, configure_resources,
    test_resources, waiting_for_capacity,
};
use commands::success;
use quant_support::{FOUR_RUNS, setup};
use rnaa_storage::error::Condition;
use rnaa_storage::{ProjectConfig, RunState, generations::OutputGroup, resources::ResourcePool};
use std::fs;
const RUN: &[&str] = &[
    "quant",
    "--preprocess",
    "--preprocess-bypass",
    "--worker-budget",
    "1",
    "--threads",
    "1",
    "--preprocess-threads",
    "1",
];

#[test]
fn preprocessing_waits_without_scanning_and_reuses_the_released_capacity() {
    let (root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, 1, false));
    // Long descriptions make trimming need more memory than input capture.
    // Repeating the read thousands of times would make it look like an adapter.
    let raw = paths.raw_run_dir("RUN1").join("reads.fastq");
    let reads = fs::read_to_string(&raw).unwrap().repeat(200);
    let padding = "x".repeat(4 * 1024 * 1024 / (reads.lines().count() / 4));
    let padded: String = reads
        .lines()
        .enumerate()
        .map(|(line, text)| match line % 4 {
            0 => format!("{text} {padding}\n"),
            _ => format!("{text}\n"),
        })
        .collect();
    fs::write(&raw, padded).unwrap();
    quant_support::record_raw(&db, "RUN1", &raw);
    let pool_path = root.path().join("pool");
    let config = configure_resources(&paths, &db, test_resources(&pool_path, 1, 512, 15));
    let pool = ResourcePool::open(&pool_path).unwrap();
    let held = block_memory(&pool, &config, root.path(), 444 * 1024 * 1024);
    let metrics = root.path().join("metrics.json");
    let spawn = || {
        waiting_for_capacity(
            &db,
            root.path(),
            "preprocess",
            "preprocess.engine",
            commands::measured_command(root.path(), &metrics).args(RUN),
        )
    };
    let (mut cancelled, attempt) = spawn();
    assert_only_reservation(&pool, &held);
    assert!(db.cancel_job(&attempt).unwrap());
    assert!(
        !cancelled
            .wait_exit("cancelled preprocessing wait")
            .success()
    );
    assert_eq!(
        db.job_attempts([attempt.as_str()]).unwrap()[attempt.as_str()].state,
        "CANCELLED"
    );
    let report: serde_json::Value = crate::support::tables::read_json(&metrics);
    assert_eq!(report["metrics"]["counters"]["fastq_decode_passes"], 0);
    assert!(db.generation_heads().unwrap().iter().all(|head| {
        !matches!(
            head.output_group,
            OutputGroup::Preprocess | OutputGroup::Quant
        )
    }));
    assert_only_reservation(&pool, &held);

    let (mut resumed, _) = spawn();
    assert_only_reservation(&pool, &held);
    drop(held);
    resumed.assert_success(root.path(), "preprocessing after capacity was released");
    let report: serde_json::Value = crate::support::tables::read_json(&metrics);
    assert_eq!(report["metrics"]["counters"]["fastq_decode_passes"], 2);
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    assert_no_reservations(&pool);
}

#[test]
fn observed_read_shape_above_capacity_refuses_without_reopening_fastq() {
    use std::io::Write;

    let (root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, 1, false));
    let raw = paths.raw_run_dir("RUN1").join("reads.fastq");
    let mut input = fs::OpenOptions::new().append(true).open(&raw).unwrap();
    writeln!(
        input,
        "@long\n{}\n+\n{}",
        "ACGT".repeat(524_288),
        "I".repeat(2_097_152)
    )
    .unwrap();
    drop(input);
    quant_support::record_raw(&db, "RUN1", &raw);
    configure_project(&paths, &db, |config| {
        config.quant.fastq_max_line_mb = 4;
        config.resources = test_resources(&root.path().join("pool"), 1, 100, 1);
    });
    let metrics = root.path().join("prefix-metrics.json");
    let output = commands::measured_command(root.path(), &metrics)
        .args(RUN)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert_run_failure_conditions(&db, 0, "preprocess", &["RUN1"], Condition::ResourceRefused);
    let report: serde_json::Value = crate::support::tables::read_json(metrics);
    assert_eq!(report["metrics"]["counters"]["fastq_decode_passes"], 1);
    assert_no_generation(&db, OutputGroup::Preprocess, "RUN1");
}

#[test]
fn insufficient_resources_cannot_bypass_and_healthy_outputs_ignore_lowered_limits() {
    let (root, paths, db) = temporary_project(|root| setup(root, false));
    let pool_path = root.path().join("pool");
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources = crate::support::worker::test_resources(&pool_path, 1, 1, 1);
    let runs = FOUR_RUNS;
    let metrics = root.path().join("refused-metrics.json");
    for memory_mb in [1, 64] {
        config.resources.memory_mb = memory_mb;
        save_config(&paths, &db, &config);
        let before = db
            .list_events(1)
            .unwrap()
            .first()
            .map_or(0, |event| event.id);
        let refused = commands::measured_command(root.path(), &metrics)
            .args(RUN)
            .output()
            .unwrap();
        assert!(!refused.status.success());
        let report: serde_json::Value = crate::support::tables::read_json(&metrics);
        assert_eq!(report["metrics"]["counters"]["fastq_decode_passes"], 0);
        assert_run_failure_conditions(&db, before, "preprocess", &runs, Condition::ResourceRefused);
        for run in runs {
            assert_eq!(run_state(&db, run), RunState::PreprocessFailed);
            assert_no_generation(&db, OutputGroup::Preprocess, run);
            assert_no_generation(&db, OutputGroup::Quant, run);
        }
    }
    let pool = ResourcePool::open(&pool_path).unwrap();
    assert_no_reservations(&pool);
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 512;
    save_config(&paths, &db, &config);
    success(root.path(), RUN);
    assert_no_reservations(&pool);
    let current = crate::support::catalog::generation_head(&db, OutputGroup::Preprocess, "RUN1")
        .preprocess_dir();
    let report: serde_json::Value = crate::support::tables::read_json(current.join("fasterp.json"));
    assert_eq!(report["mode"], "single");
    assert!(report.get("execution").is_none());
    let manifest: rnaa_storage::StageManifest =
        crate::support::tables::read_json(current.join("rnaa_preprocess_manifest.json"));
    let execution = &manifest.parameters["resource_execution"];
    assert_eq!(
        execution["resource_reservation"]["owner"]["stage"],
        "preprocess.engine"
    );
    assert_eq!(
        execution["resource_reservation"]["requested"]["cpu_threads"],
        1
    );
    let heads = db.generation_heads().unwrap();
    let attempts = db.list_job_attempts(100).unwrap().len();
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 1;
    let unavailable_pool = root.path().join("unavailable-pool");
    fs::write(&unavailable_pool, "not a directory").unwrap();
    config.resources.pool_root = unavailable_pool.display().to_string();
    save_config(&paths, &db, &config);
    success(root.path(), RUN);
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(db.list_job_attempts(100).unwrap().len(), attempts);
    assert_no_reservations(&pool);
}
