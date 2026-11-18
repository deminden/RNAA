//! Large upstream metadata is admitted before decode and rechecked after waits.
use crate::support;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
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
fn exercise(custom: bool) {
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
    if custom {
        self::support::tables::export_matrix(
            paths
                .with_generation_heads(&db)
                .unwrap()
                .de_project_dir(db.project_id())
                .join("vst.h5"),
            &matrix,
        )
        .unwrap();
    }
    let original = fs::read_to_string(paths.samplesheet_path()).unwrap();
    let mut larger = String::new();
    for (index, line) in original.lines().enumerate() {
        larger.push_str(line);
        larger.push('\t');
        larger.push_str(if index == 0 { "notes" } else { "N" });
        if index > 0 {
            larger.push_str(&"N".repeat(8192));
        }
        larger.push('\n');
    }
    fs::write(paths.samplesheet_path(), &larger).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&paths.config_path).unwrap();
    let pool = ResourcePool::open(std::path::Path::new(&config.resources.pool_root)).unwrap();
    let generations = || {
        let conn = rusqlite::Connection::open(db.path()).unwrap();
        conn.query_row(
            "SELECT COUNT(*) FROM artifact_generations WHERE output_group='corr'",
            [],
            |row| row.get::<_, i64>(0),
        )
        .unwrap()
    };
    for mode in ["cancel", "source", "catalog", "success"] {
        let held = match pool
            .try_reserve(
                config.resources.limits().unwrap(),
                ReservationOwner {
                    project_root: root.path().into(),
                    attempt_id: format!("metadata-{mode}"),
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
        let before = generations();
        let log = paths.logs_dir.join("corr.log");
        let _ = fs::remove_file(&log);
        let stderr = root.path().join("metadata.stderr");
        let mut command = Command::new(env!("CARGO_BIN_EXE_rnaa"));
        command.arg("--root").arg(root.path()).arg("corr");
        if custom {
            command.arg("--matrix").arg(&matrix);
        }
        let mut worker = Worker(
            command
                .args([
                    "--adjust",
                    "none",
                    "--geneset",
                    "all",
                    "--out",
                    "edges:topk=6",
                ])
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::from(fs::File::create(&stderr).unwrap()))
                .spawn()
                .unwrap(),
        );
        let started = Instant::now();
        let attempt = loop {
            let active = db
                .list_job_attempts(100)
                .unwrap()
                .into_iter()
                .find(|j| j.stage == "corr" && j.state == "RUNNING");
            let text = fs::read_to_string(&log).unwrap_or_default();
            if let Some(active) = active
                && text.lines().any(|line| {
                    line.contains("corr.metadata-prepare")
                        && line.contains("waiting for shared resource capacity")
                })
            {
                assert!(
                    db.list_events(1000)
                        .unwrap()
                        .iter()
                        .any(|event| event.message == "metadata resources planned"
                            && event.context["attempt_id"] == active.attempt_id
                            && event.context["memory_bytes"].as_u64().unwrap() > 128 * 1024 * 1024)
                );
                break active.attempt_id;
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "worker exited before metadata wait: {}\n{text}",
                fs::read_to_string(&stderr).unwrap()
            );
            assert!(
                started.elapsed() < Duration::from_secs(15),
                "metadata did not wait: {text}"
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let usage = pool.snapshot().unwrap();
        assert_eq!(usage.reservations.len(), 1);
        assert_eq!(usage.cpu_threads, 0);
        assert_eq!(usage.memory_bytes, 384 * 1024 * 1024);
        assert_eq!(
            generations(),
            before,
            "generation created before metadata admission"
        );
        let staging = fs::read_dir(&paths.support_dir)
            .unwrap()
            .filter_map(Result::ok)
            .find(|entry| {
                entry
                    .file_name()
                    .to_string_lossy()
                    .starts_with("rnaa-corr-metadata-")
            })
            .expect("owned metadata staging directory missing");
        assert!(
            fs::read_dir(staging.path()).unwrap().next().is_none(),
            "metadata files were written before admission"
        );
        let mut restore = None;
        let held = match mode {
            "cancel" => {
                assert!(db.cancel_job(&attempt).unwrap());
                Some(held)
            }
            "source" => {
                fs::write(paths.samplesheet_path(), larger.replacen('N', "M", 1)).unwrap();
                drop(held);
                None
            }
            "catalog" => {
                let old = db.get_run("RUN1").unwrap().unwrap();
                let mut changed = old.clone();
                changed
                    .metadata
                    .insert("operational_note".into(), "x".repeat(4096));
                db.upsert_run(&changed).unwrap();
                restore = Some(old);
                drop(held);
                None
            }
            _ => {
                drop(held);
                None
            }
        };
        let started = Instant::now();
        let status = loop {
            if let Some(status) = worker.0.try_wait().unwrap() {
                break status;
            }
            assert!(
                started.elapsed() < Duration::from_secs(30),
                "metadata worker did not stop: {}",
                fs::read_to_string(&stderr).unwrap()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        assert_eq!(
            status.success(),
            mode == "success",
            "{mode}: {}",
            fs::read_to_string(&stderr).unwrap()
        );
        if let Some(old) = restore {
            db.upsert_run(&old).unwrap();
        }
        fs::write(paths.samplesheet_path(), &larger).unwrap();
        drop(held);
        assert!(pool.snapshot().unwrap().reservations.is_empty());
        if mode == "success" {
            let current = db
                .generation_head(OutputGroup::Corr, db.project_id())
                .unwrap()
                .unwrap();
            assert_ne!(current, previous);
            assert!(db.verify_generation_head(&current).unwrap());
            assert!(
                db.list_events(1000)
                    .unwrap()
                    .iter()
                    .any(|event| event.message == "metadata resources admitted"
                        && event.context["attempt_id"] == attempt)
            );
        } else {
            assert_eq!(
                db.generation_head(OutputGroup::Corr, db.project_id())
                    .unwrap()
                    .unwrap(),
                previous
            );
            assert_eq!(generations(), before);
        }
        assert!(db.verify_generation_head(&previous).unwrap());
    }
    let healthy = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 1;
    config.save(&paths.config_path).unwrap();
    let mut args = vec![
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "all",
        "--out",
        "edges:topk=6",
    ];
    if custom {
        args.extend(["--matrix", matrix.to_str().unwrap()]);
    }
    let denied = command(root.path(), &args);
    assert!(!denied.status.success());
    assert!(String::from_utf8_lossy(&denied.stderr).contains("resource admission failed"));
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        healthy
    );
    assert!(db.verify_generation_head(&healthy).unwrap());
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}
#[test]
fn producer_metadata_waits_without_cpu_and_rejects_changed_sources_or_catalogs() {
    exercise(false);
}
#[test]
fn custom_metadata_waits_without_cpu_and_rejects_changed_sources_or_catalogs() {
    exercise(true);
}
