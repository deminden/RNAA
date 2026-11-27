//! Real CLI processes coordinate through the same pool and recover capacity.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::published_paths;
use crate::support::catalog::run_state;
use crate::support::commands;
use crate::support::quant as quant_support;
use crate::support::worker::assert_no_reservations;
use commands::success;
use quant_support::{FOUR_RUNS, setup};
use rnaa_storage::{RunState, generations::OutputGroup, resources::ResourcePool};
use std::fs;

use crate::support::worker::{
    block_single_cpu, cancel_waiting_peer, configure_resources, test_resources,
};

#[test]
fn independent_cli_waits_cancel_without_claims_and_remaining_project_completes() {
    let root = tempfile::tempdir().unwrap();
    let a = root.path().join("a");
    let b = root.path().join("b");
    fs::create_dir_all(&a).unwrap();
    fs::create_dir_all(&b).unwrap();
    let (paths_a, db_a) = setup(&a, false);
    let (paths_b, db_b) = setup(&b, false);
    let pool_root = root.path().join("pool");
    let resources = test_resources(&pool_root, 1, 512, 20);
    let config = configure_resources(&paths_a, &db_a, resources.clone());
    configure_resources(&paths_b, &db_b, resources);
    let pool = ResourcePool::open(&pool_root).unwrap();
    let held = block_single_cpu(&pool, &config, root.path());
    let command = |root: &std::path::Path| {
        let mut command = commands::root_command(root);
        command.args(["quant", "--worker-budget", "1", "--threads", "1"]);
        command
    };
    cancel_waiting_peer(
        [(&a, &db_a, command(&a)), (&b, &db_b, command(&b))],
        "quant",
        "quantification waiting for shared resources",
        &pool,
        held,
        || {
            for db in [&db_a, &db_b] {
                assert_no_generation(db, OutputGroup::Quant, "RUN1");
            }
        },
    );
    let current = published_paths(&paths_b, &db_b);
    let mut index_ids = std::collections::BTreeSet::new();
    for run in FOUR_RUNS {
        assert_eq!(run_state(&db_b, run), RunState::QuantDone);
        let manifest: serde_json::Value = crate::support::tables::quant_manifest(&current, run);
        let claims = manifest["parameters"]["resource_execution"]["reservations"]
            .as_array()
            .unwrap();
        assert_eq!(claims.len(), 2);
        let index = claims
            .iter()
            .find(|c| c["owner"]["stage"] == "quant.index")
            .unwrap();
        index_ids.insert(index["reservation_id"].as_str().unwrap().to_string());
    }
    assert_eq!(index_ids.len(), 1);
    assert_no_reservations(&pool);
}

#[test]
fn constrained_preprocessing_and_quantification_feed_all_waves_without_deadlock() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path(), false);
    let pool_root = root.path().join("pool");
    configure_resources(&paths, &db, test_resources(&pool_root, 2, 224, 20));
    success(
        root.path(),
        &[
            "quant",
            "--preprocess",
            "--worker-budget",
            "2",
            "--threads",
            "1",
            "--preprocess-threads",
            "1",
        ],
    );
    for run in FOUR_RUNS {
        assert_eq!(run_state(&db, run), RunState::QuantDone);
    }
    assert_no_reservations(&ResourcePool::open(&pool_root).unwrap());
}
