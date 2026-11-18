//! Native model admission waits retain scalar plans, never decoded model state.
use crate::support;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    metadata::{ColumnSpec, ColumnType},
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
};
use std::{
    fs,
    io::Read,
    path::Path,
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

#[test]
fn larger_exact_source_cache_validation_is_admitted_without_refitting_or_new_generation() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["normalize"]);
    let original = fs::read_to_string(paths.samplesheet_path()).unwrap();
    let mut expanded = String::new();
    for (index, line) in original.lines().enumerate() {
        expanded.push_str(line);
        expanded.push('\t');
        if index == 0 {
            expanded.push_str("large_group");
        } else {
            expanded.push_str(if index <= 4 { "control_" } else { "treated_" });
            expanded.push_str(&"x".repeat(20 * 1024));
        }
        expanded.push('\n');
    }
    fs::write(paths.samplesheet_path(), expanded).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config
        .metadata
        .columns
        .insert("large_group".into(), ColumnSpec::new(ColumnType::Factor));
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&paths.config_path).unwrap();
    let args = [
        "corr",
        "--adjust",
        "residualize",
        "--model",
        "~ large_group",
        "--geneset",
        "all",
        "--out",
        "edges:topk=5",
    ];
    success(root.path(), &args);
    let head = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    let descriptor = head
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id())
        .join("rnaa_corr_request.json");
    assert!(
        fs::metadata(descriptor).unwrap().len() > 128 * 1024,
        "fixture did not exceed the bounded-cache envelope"
    );
    let events = db.list_events(1000).unwrap();
    let fitted = events
        .iter()
        .filter(|event| event.message == "model preparation resources admitted")
        .count();
    let pool = ResourcePool::open(Path::new(&config.resources.pool_root)).unwrap();
    let held = match pool
        .try_reserve(
            config.resources.limits().unwrap(),
            ReservationOwner {
                project_root: root.path().into(),
                attempt_id: "cache-blocker".into(),
                stage: "test.cache".into(),
                run_accession: None,
            },
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
        )
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected contention"),
    };
    let mut worker = Worker(
        Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(root.path())
            .args(args)
            .env("RUST_LOG", "info")
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap(),
    );
    let start = Instant::now();
    let attempt = loop {
        let job = db
            .list_job_attempts(100)
            .unwrap()
            .into_iter()
            .find(|j| j.stage == "corr" && j.state == "RUNNING");
        let log = fs::read_to_string(paths.logs_dir.join("corr.log")).unwrap_or_default();
        if let Some(job) = job
            && log.lines().any(|line| {
                line.contains("corr.metadata-inspect")
                    && line.contains("waiting for shared resource capacity")
            })
        {
            break job.attempt_id;
        }
        assert!(
            worker.0.try_wait().unwrap().is_none(),
            "cache validation exited before admission"
        );
        assert!(
            start.elapsed() < Duration::from_secs(15),
            "large cache validation did not wait: {log}"
        );
        std::thread::sleep(Duration::from_millis(10));
    };
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    drop(held);
    let (status, error) = wait(&mut worker);
    assert!(status.success(), "{error}");
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        head
    );
    let events = db.list_events(1000).unwrap();
    assert!(
        events
            .iter()
            .any(|event| event.message == "model cache resources admitted"
                && event.context["attempt_id"] == attempt)
    );
    assert_eq!(
        events
            .iter()
            .filter(|event| event.message == "model preparation resources admitted")
            .count(),
        fitted,
        "a verified cache hit repeated the native correlation model fit"
    );
    assert!(db.verify_generation_head(&head).unwrap());
}
fn wait(worker: &mut Worker) -> (std::process::ExitStatus, String) {
    let start = Instant::now();
    let status = loop {
        if let Some(status) = worker.0.try_wait().unwrap() {
            break status;
        }
        assert!(
            start.elapsed() < Duration::from_secs(30),
            "model worker did not stop"
        );
        std::thread::sleep(Duration::from_millis(10));
    };
    let mut error = String::new();
    worker
        .0
        .stderr
        .take()
        .unwrap()
        .read_to_string(&mut error)
        .unwrap();
    (status, error)
}

#[test]
fn model_planning_releases_claims_before_fitting_and_rechecks_sources_after_waits() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["normalize"]);
    success(
        root.path(),
        &[
            "corr",
            "--adjust",
            "none",
            "--geneset",
            "all",
            "--out",
            "edges:topk=5",
        ],
    );
    let previous = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    let matrix = root.path().join("external.tsv");
    self::support::tables::export_matrix(
        paths
            .with_generation_heads(&db)
            .unwrap()
            .de_project_dir(db.project_id())
            .join("vst.h5"),
        &matrix,
    )
    .unwrap();
    let original = fs::read(&matrix).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&paths.config_path).unwrap();
    let pool = ResourcePool::open(Path::new(&config.resources.pool_root)).unwrap();
    for mode in ["cancel", "change", "success"] {
        let held = match pool
            .try_reserve(
                config.resources.limits().unwrap(),
                ReservationOwner {
                    project_root: root.path().into(),
                    attempt_id: format!("block-{mode}"),
                    stage: "test.memory".into(),
                    run_accession: None,
                },
                ResourceRequest {
                    memory_bytes: 384 * 1024 * 1024,
                    ..Default::default()
                },
            )
            .unwrap()
        {
            Admission::Granted(held) => held,
            Admission::Wait(_) => panic!("unexpected contention"),
        };
        let count = || {
            let connection = rusqlite::Connection::open(db.path()).unwrap();
            connection
                .query_row("SELECT COUNT(*) FROM artifact_generations", [], |row| {
                    row.get::<_, i64>(0)
                })
                .unwrap()
        };
        let initial_generations = count();
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root.path())
                .args([
                    "corr",
                    "--matrix",
                    matrix.to_str().unwrap(),
                    "--adjust",
                    "residualize",
                    "--model",
                    "~ condition",
                    "--geneset",
                    "all",
                    "--out",
                    "edges:topk=6",
                ])
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap(),
        );
        let start = Instant::now();
        let attempt = loop {
            let job = db
                .list_job_attempts(100)
                .unwrap()
                .into_iter()
                .find(|job| job.stage == "corr" && job.state == "RUNNING");
            if let Some(job) = job {
                let planned = db.list_events(1000).unwrap().iter().any(|event| {
                    event.message == "model preparation resources planned"
                        && event.context["attempt_id"] == job.attempt_id
                        && event.context["memory_bytes"].as_u64().unwrap() > 128 * 1024 * 1024
                });
                let log = fs::read_to_string(paths.logs_dir.join("corr.log")).unwrap_or_default();
                if planned
                    && log.lines().any(|line| {
                        line.contains("corr.model-prepare")
                            && line.contains("waiting for shared resource capacity")
                    })
                {
                    break job.attempt_id;
                }
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "model worker exited before its admission wait"
            );
            assert!(
                start.elapsed() < Duration::from_secs(15),
                "model worker never reached fitting admission"
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let waiting = pool.snapshot().unwrap();
        assert_eq!(waiting.reservations.len(), 1);
        assert_eq!(waiting.cpu_threads, 0);
        assert_eq!(waiting.memory_bytes, 384 * 1024 * 1024);
        assert_eq!(
            count(),
            initial_generations,
            "generation began before fitting capacity was admitted"
        );
        if mode == "cancel" {
            assert!(db.cancel_job(&attempt).unwrap());
        }
        if mode == "change" {
            let mut altered = original.clone();
            let begin = altered.iter().position(|b| *b == b'\n').unwrap() + 1;
            let offset = altered[begin..]
                .iter()
                .position(u8::is_ascii_digit)
                .unwrap()
                + begin;
            altered[offset] = if altered[offset] == b'1' { b'2' } else { b'1' };
            fs::write(&matrix, altered).unwrap();
        }
        if mode == "cancel" {
            let (status, _) = wait(&mut worker);
            assert!(!status.success());
            assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
            drop(held);
        } else {
            drop(held);
            let (status, error) = wait(&mut worker);
            if mode == "change" {
                assert!(!status.success(), "changed source was accepted");
                assert!(
                    error.contains("witness") || error.contains("changed"),
                    "{error}"
                );
                fs::write(&matrix, &original).unwrap();
            } else {
                assert!(status.success(), "{error}");
            }
        }
        assert!(pool.snapshot().unwrap().reservations.is_empty());
        let head = db
            .generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap();
        if mode != "success" {
            assert_eq!(head, previous);
            assert_eq!(count(), initial_generations);
        } else {
            assert_ne!(head.generation_id, previous.generation_id);
            assert!(
                !head
                    .payload_path
                    .join("metadata/.rnaa_corr_request_work.json")
                    .exists()
            );
            assert!(head.payload_path.join("corr/model_design.json").is_file());
            assert!(db.verify_generation_head(&head).unwrap());
            // Exact-source cached models do not require a functioning work pool.
            let invalid = root.path().join("not-a-pool");
            fs::write(&invalid, "file").unwrap();
            let mut config = ProjectConfig::load(&paths.config_path).unwrap();
            config.resources.pool_root = invalid.display().to_string();
            config.resources.memory_mb = 1;
            config.save(&paths.config_path).unwrap();
            let reused = command(
                root.path(),
                &[
                    "corr",
                    "--matrix",
                    matrix.to_str().unwrap(),
                    "--adjust",
                    "residualize",
                    "--model",
                    "~ condition",
                    "--geneset",
                    "all",
                    "--out",
                    "edges:topk=6",
                ],
            );
            assert!(
                reused.status.success(),
                "{}",
                String::from_utf8_lossy(&reused.stderr)
            );
            assert_eq!(
                db.generation_head(OutputGroup::Corr, db.project_id())
                    .unwrap()
                    .unwrap(),
                head
            );
        }
    }
}
