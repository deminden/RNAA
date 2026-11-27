//! Module work waits independently and never replaces a result on failure.
use crate::support;
use crate::support::catalog::{event_count, project_head};
use crate::support::commands::{
    corr_unadjusted, fails_with_condition, measured_command, module_options,
};
use crate::support::worker::assert_no_reservations;
use rnaa_storage::{
    ProjectConfig, error::Condition, generations::OutputGroup, resources::ResourcePool,
    util::compute_sha256,
};
use std::{fs, path::Path};
use support::native::success;

use crate::support::worker::{fail_capacity_wait, waiting_for_capacity};
fn arguments(gmt: &Path) -> Vec<&str> {
    let mut args = corr_unadjusted("topvar:100", "edges:topk=5").to_vec();
    args.extend(module_options(gmt));
    args.extend(["--fgsea-min-size", "2"]);
    args
}

#[test]
fn module_waits_without_cpu_and_cancel_or_changed_pathways_preserve_history() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &["normalize"]);
    let gmt = root.path().join("pathways.gmt");
    let original = b"PATH\tsynthetic\tG0000\tG0001\tG0002\n";
    fs::write(&gmt, original).unwrap();
    let pool_root = root.path().join("module-pool");
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 30);
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments(&gmt));
    let previous = project_head(&db, OutputGroup::Corr);
    let output = previous
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id())
        .join("module_fgsea.tsv");
    let hash = compute_sha256(&output).unwrap();
    let pool = ResourcePool::open(&pool_root).unwrap();
    let metrics = root.path().join("worker.metrics.json");
    let pending = root.path().join("wide-pathway.gmt");
    let pending_args = arguments(&pending);
    let mut description = b"PATH\t".to_vec();
    description.resize(18 * 1024 * 1024, b'D');
    description.extend_from_slice(b"\tG0000\tG0001\tG0002\n");
    for cancel in [true, false] {
        description[0] = b'P';
        fs::write(&pending, &description).unwrap();
        let held =
            crate::support::worker::block_memory(&pool, &config, root.path(), 256 * 1024 * 1024);
        let waiting = waiting_for_capacity(
            &db,
            root.path(),
            "corr",
            "corr.modules",
            measured_command(root.path(), &metrics).args(&pending_args),
        );
        fail_capacity_wait(
            waiting,
            (&db, &pool),
            held,
            &metrics,
            (!cancel).then_some(|| {
                description[0] = b'Q';
                fs::write(&pending, &description).unwrap();
            }),
        );
        assert_eq!(project_head(&db, OutputGroup::Corr), previous);
        assert_eq!(compute_sha256(&output).unwrap(), hash);
    }
    description[0] = b'P';
    fs::write(&pending, &description).unwrap();
    // An impossible fresh module claim must fail before graph computation.
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 256;
    config.save(&paths.config_path).unwrap();
    let adjustment_count = || event_count(&db, "corr", "adjustment resources admitted");
    let adjusted = adjustment_count();
    fails_with_condition(root.path(), &pending_args, Condition::ResourceRefused);
    assert_eq!(
        adjustment_count(),
        adjusted + 1,
        "capacity refusal happened before the intended module phase"
    );
    assert_eq!(project_head(&db, OutputGroup::Corr), previous);
    assert_no_reservations(&pool);
    // Returning to the original request reuses it without opening an invalid pool.
    let unavailable = root.path().join("unavailable-pool");
    fs::write(&unavailable, b"not a directory").unwrap();
    config.resources.pool_root = unavailable.display().to_string();
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments(&gmt));
    assert_eq!(project_head(&db, OutputGroup::Corr), previous);
}
