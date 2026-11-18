//! Fresh analysis reserves capacity; verified reuse does not require it.
use crate::support;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
    util::compute_sha256,
};
use std::fs;
use support::native::{command, setup, success};

use crate::support::worker::Worker;

#[test]
fn impossible_analysis_budget_preserves_results_and_healthy_history_reuses() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["normalize"]);
    let previous = db
        .generation_head(OutputGroup::De, db.project_id())
        .unwrap()
        .unwrap();
    let output = previous
        .paths(&paths)
        .unwrap()
        .de_project_dir(db.project_id())
        .join("vst.h5");
    let hash = compute_sha256(&output).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.memory_mb = 1;
    config.resources.disk_headroom_mb = 0;
    config.save(&paths.config_path).unwrap();
    success(root.path(), &["normalize"]);
    let failed = command(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("resource admission failed"));
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())
            .unwrap()
            .unwrap()
            .generation_id,
        previous.generation_id
    );
    assert_eq!(compute_sha256(&output).unwrap(), hash);
    config.resources.memory_mb = 512;
    config.save(&paths.config_path).unwrap();
    success(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    assert!(
        ResourcePool::open(&root.path().join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
}

#[test]
fn analysis_waits_without_cpu_and_cancellation_or_changed_inputs_preserve_head() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["normalize"]);
    let previous = db
        .generation_head(OutputGroup::De, db.project_id())
        .unwrap()
        .unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.path().join("pool");
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 30;
    config.save(&paths.config_path).unwrap();
    let pool = ResourcePool::open(&pool_root).unwrap();
    for cancel in [true, false] {
        let held = match pool
            .try_reserve(
                config.resources.limits().unwrap(),
                ReservationOwner {
                    project_root: root.path().into(),
                    attempt_id: "blocker".into(),
                    stage: "test.memory".into(),
                    run_accession: None,
                },
                ResourceRequest {
                    memory_bytes: 512 * 1024 * 1024,
                    ..Default::default()
                },
            )
            .unwrap()
        {
            Admission::Granted(held) => held,
            Admission::Wait(_) => panic!("unexpected contention"),
        };
        // A healthy existing request still succeeds while all memory is held.
        success(root.path(), &["normalize"]);
        let log = paths.logs_dir.join("deseq2.log");
        let _ = fs::remove_file(&log);
        let mut worker = Worker::spawn(
            root.path(),
            &["deseq2", "--contrast", "condition", "B", "A"],
        );
        let attempt = crate::support::worker::waiting_for_capacity(
            &db,
            &log,
            "deseq2",
            "deseq2.request-inspect",
            &mut worker,
        );
        assert_eq!(pool.snapshot().unwrap().cpu_threads, 0);
        let abundance = paths
            .quant_run_dir(&db.list_runs().unwrap()[0].run_accession, "kallistors")
            .join("abundance.tsv");
        let original = fs::read(&abundance).unwrap();
        if cancel {
            assert!(db.cancel_job(&attempt).unwrap());
        } else {
            fs::write(&abundance, b"changed during admission\n").unwrap();
        }
        // Leave memory held for cancellation; release it for input revalidation.
        let held = if cancel {
            Some(held)
        } else {
            drop(held);
            None
        };
        let status = worker.wait_exit("worker did not stop");
        assert!(!status.success());
        assert_eq!(
            db.generation_head(OutputGroup::De, db.project_id())
                .unwrap()
                .unwrap()
                .generation_id,
            previous.generation_id
        );
        drop(held);
        assert!(pool.snapshot().unwrap().reservations.is_empty());
        fs::write(abundance, original).unwrap();
    }
}
