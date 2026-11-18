//! Module validation waits independently and never replaces a result on failure.
use crate::support;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
    util::compute_sha256,
};
use std::{
    fs,
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};
use support::native::{command, setup, success};

struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
fn arguments<'a>(gmt: &'a str, permutations: &'static str) -> Vec<&'a str> {
    vec![
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:100",
        "--out",
        "edges:topk=5",
        "--module-gmt",
        gmt,
        "--module-min-size",
        "2",
        "--fgsea-min-size",
        "2",
        "--fgsea-permutations",
        permutations,
    ]
}

#[test]
fn module_validation_waits_without_cpu_and_cancel_or_changed_pathways_preserve_history() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["normalize"]);
    let gmt = root.path().join("pathways.gmt");
    let original = b"PATH\tsynthetic\tG0000\tG0001\tG0002\n";
    fs::write(&gmt, original).unwrap();
    let gmt_arg = gmt.to_str().unwrap();
    let pool_root = root.path().join("module-pool");
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 30;
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments(gmt_arg, "100"));
    let previous = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    let output = previous
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id())
        .join("module_fgsea.tsv");
    let hash = compute_sha256(&output).unwrap();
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
                    memory_bytes: 256 * 1024 * 1024,
                    ..Default::default()
                },
            )
            .unwrap()
        {
            Admission::Granted(held) => held,
            Admission::Wait(_) => panic!("unexpected contention"),
        };
        let log = paths.logs_dir.join("corr.log");
        let _ = fs::remove_file(&log);
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root.path())
                .args(arguments(gmt_arg, "8000000"))
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()
                .unwrap(),
        );
        let started = Instant::now();
        let attempt = loop {
            let logs = fs::read_to_string(&log).unwrap_or_default();
            let active = db
                .list_job_attempts(100)
                .unwrap()
                .into_iter()
                .find(|job| job.stage == "corr" && job.state == "RUNNING");
            if logs.contains("corr.module-validate")
                && logs.contains("waiting for shared resource capacity")
                && let Some(active) = active
            {
                break active.attempt_id;
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "worker exited before module validation wait: {logs}"
            );
            assert!(
                started.elapsed() < Duration::from_secs(15),
                "module validation did not wait: {logs}"
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let usage = pool.snapshot().unwrap();
        assert_eq!(usage.cpu_threads, 0);
        assert_eq!(usage.memory_bytes, 256 * 1024 * 1024);
        assert_eq!(usage.reservations.len(), 1);
        let held = if cancel {
            assert!(db.cancel_job(&attempt).unwrap());
            Some(held)
        } else {
            let mut changed = original.to_vec();
            changed[0] = b'Q';
            fs::write(&gmt, changed).unwrap();
            drop(held);
            None
        };
        let started = Instant::now();
        let status = loop {
            if let Some(status) = worker.0.try_wait().unwrap() {
                break status;
            }
            assert!(
                started.elapsed() < Duration::from_secs(15),
                "worker did not stop after cancellation/input change"
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        assert!(!status.success());
        assert_eq!(
            db.generation_head(OutputGroup::Corr, db.project_id())
                .unwrap()
                .unwrap(),
            previous
        );
        assert_eq!(compute_sha256(&output).unwrap(), hash);
        drop(held);
        assert!(pool.snapshot().unwrap().reservations.is_empty());
        fs::write(&gmt, original).unwrap();
    }
    // An impossible fresh validation claim must fail before graph computation.
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 256;
    config.save(&paths.config_path).unwrap();
    let adjustment_count = || {
        db.list_events(1000)
            .unwrap()
            .iter()
            .filter(|event| event.message == "adjustment resources admitted")
            .count()
    };
    let adjusted = adjustment_count();
    let denied = command(root.path(), &arguments(gmt_arg, "8000000"));
    assert!(!denied.status.success());
    assert!(String::from_utf8_lossy(&denied.stderr).contains("resource admission failed"));
    assert_eq!(
        adjustment_count(),
        adjusted + 1,
        "capacity refusal happened before the intended module phase"
    );
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        previous
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    // Returning to the original request reuses it without opening an invalid pool.
    let unavailable = root.path().join("unavailable-pool");
    fs::write(&unavailable, b"not a directory").unwrap();
    config.resources.pool_root = unavailable.display().to_string();
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments(gmt_arg, "100"));
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        previous
    );
}
