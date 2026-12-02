//! Fresh analysis reserves capacity; verified reuse does not require it.
use crate::support;
use crate::support::catalog::{project_head, published_vst};
use crate::support::commands::fails_with_condition;
use rnaa_storage::error::Condition;
use rnaa_storage::{
    ProjectConfig,
    generations::OutputGroup,
    resources::ResourcePool,
    util::{Sha256, file_checksum},
};
use std::fs;
use support::native::success;

use crate::support::worker::{assert_no_reservations, fail_command_at_capacity_wait};

const WALD: &[&str] = &["deseq2", "--contrast", "condition", "B", "A"];

#[test]
fn impossible_analysis_budget_preserves_results_and_healthy_history_reuses() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &["normalize"]);
    let previous = project_head(&db, OutputGroup::De);
    let output = published_vst(&paths, &db);
    let hash = file_checksum::<Sha256>(&output).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.memory_mb = 1;
    config.resources.disk_headroom_mb = 0;
    config.save(&paths.config_path).unwrap();
    success(root.path(), &["normalize"]);
    fails_with_condition(root.path(), WALD, Condition::ResourceRefused);
    assert_eq!(project_head(&db, OutputGroup::De), previous);
    assert_eq!(file_checksum::<Sha256>(&output).unwrap(), hash);
    config.resources.memory_mb = 512;
    config.save(&paths.config_path).unwrap();
    success(root.path(), WALD);
    assert_no_reservations(&ResourcePool::open(&root.path().join("pool")).unwrap());
}

#[test]
fn analysis_waits_without_cpu_and_cancellation_or_changed_inputs_preserve_head() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &["normalize"]);
    let previous = project_head(&db, OutputGroup::De);
    let pool_root = root.path().join("pool");
    let config = crate::support::project::edit_project_config(&paths, |config| {
        config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 30)
    });
    let pool = ResourcePool::open(&pool_root).unwrap();
    let abundance = paths.quant_run_dir("RUN1").join("abundance.tsv");
    let original = fs::read(&abundance).unwrap();
    for cancel in [true, false] {
        let held =
            crate::support::worker::block_memory(&pool, &config, root.path(), 512 * 1024 * 1024);
        // A healthy existing request still succeeds while all memory is held.
        success(root.path(), &["normalize"]);
        let metrics = root.path().join(if cancel {
            "cancelled.json"
        } else {
            "changed.json"
        });
        fail_command_at_capacity_wait(
            (&db, &pool),
            (root.path(), &metrics),
            "deseq2.request-plan",
            WALD,
            held,
            (!cancel).then_some(|| {
                fs::write(&abundance, b"changed during admission\n").unwrap();
            }),
        );
        assert_eq!(project_head(&db, OutputGroup::De), previous);
        fs::write(&abundance, &original).unwrap();
    }
}
