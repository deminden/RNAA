//! Annotation contention must not pin CPU or replace the published generation.
mod support;
use flate2::read::GzDecoder;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest},
    traits::ReferenceManager,
    util::compute_sha256,
};
use rnaa_stages::corr::preflight_correlation_annotations_checked;
use std::{
    fs,
    io::Read,
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};
use support::native::{command, gzip, setup, success};

struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
fn arguments(k: &'static str) -> [&'static str; 7] {
    [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:100",
        "--out",
        k,
    ]
}

#[test]
fn annotation_waits_without_cpu_and_cancel_changed_sources_or_capacity_refusal_preserve_results() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.path().join("annotation-pool");
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 30;
    config.corr.threads = 1;
    config.save(&paths.config_path).unwrap();
    // Longer real annotation fields make annotation admission larger than the
    // preceding admitted model preparation and adjustment, without changing gene IDs.
    let gtf = std::path::Path::new(&config.refs.custom_gtf);
    let mut text = String::new();
    GzDecoder::new(fs::File::open(gtf).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let text = text.replace(
        "gene_name \"Symbol",
        &format!("gene_name \"{}Symbol", "N".repeat(32768)),
    );
    gzip(gtf, &text);
    success(root.path(), &["normalize"]);
    success(root.path(), &arguments("edges:topk=5"));
    let previous = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    let previous_paths = previous.paths(&paths).unwrap();
    let directory = previous_paths.corr_project_dir(db.project_id());
    let sidecar = directory.join("edges_topk_annotated.tsv");
    let hash = compute_sha256(&sidecar).unwrap();
    let reference = rnaa_stages::refs::EnsemblReferenceManager::new()
        .unwrap()
        .ensure_reference(&paths, &db, &config)
        .unwrap();
    let annotation = reference.gene_annotation_path.unwrap();
    let original = fs::read(&annotation).unwrap();
    let plan = preflight_correlation_annotations_checked(
        &[directory.join("edges_topk.tsv")],
        &annotation,
        &|| Ok(()),
    )
    .unwrap()
    .unwrap();
    assert!(plan.memory_bytes() > 160 * 1024 * 1024);
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 512;
    config.save(&paths.config_path).unwrap();
    let held_bytes =
        config.resources.limits().unwrap().memory_bytes - plan.memory_bytes() + 1024 * 1024;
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
                    memory_bytes: held_bytes,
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
        let stderr = root.path().join("worker.stderr");
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root.path())
                .args(arguments("edges:topk=6"))
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::from(fs::File::create(&stderr).unwrap()))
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
            if logs.contains("corr.annotate")
                && logs.contains("waiting for shared resource capacity")
                && let Some(active) = active
            {
                break active.attempt_id;
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "worker exited before annotation wait: {}\n{logs}",
                fs::read_to_string(&stderr).unwrap()
            );
            assert!(
                started.elapsed() < Duration::from_secs(20),
                "annotation did not wait: {logs}; latest events: {:?}; claims: {:?}; stderr: {}",
                db.list_events(8)
                    .unwrap()
                    .iter()
                    .map(|event| &event.message)
                    .collect::<Vec<_>>(),
                pool.snapshot()
                    .unwrap()
                    .reservations
                    .iter()
                    .map(|claim| &claim.owner.stage)
                    .collect::<Vec<_>>(),
                fs::read_to_string(&stderr).unwrap_or_default()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let usage = pool.snapshot().unwrap();
        assert_eq!(usage.cpu_threads, 0);
        assert_eq!(usage.memory_bytes, held_bytes);
        assert_eq!(usage.reservations.len(), 1);
        let held = if cancel {
            assert!(db.cancel_job(&attempt).unwrap());
            Some(held)
        } else {
            let mut changed = original.clone();
            let index = changed.iter().position(|byte| *byte == b'N').unwrap();
            changed[index] = b'M';
            fs::write(&annotation, changed).unwrap();
            drop(held);
            None
        };
        let started = Instant::now();
        let status = loop {
            if let Some(status) = worker.0.try_wait().unwrap() {
                break status;
            }
            assert!(
                started.elapsed() < Duration::from_secs(20),
                "worker did not stop: {}",
                fs::read_to_string(&stderr).unwrap()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        assert!(!status.success());
        fs::write(&annotation, &original).unwrap();
        assert_eq!(
            db.generation_head(OutputGroup::Corr, db.project_id())
                .unwrap()
                .unwrap(),
            previous
        );
        assert_eq!(compute_sha256(&sidecar).unwrap(), hash);
        assert!(db.verify_generation_head(&previous).unwrap());
        drop(held);
        assert!(pool.snapshot().unwrap().reservations.is_empty());
    }
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = (plan.memory_bytes() - 1) / (1024 * 1024);
    config.save(&paths.config_path).unwrap();
    let denied = command(root.path(), &arguments("edges:topk=6"));
    assert!(!denied.status.success());
    let error = String::from_utf8_lossy(&denied.stderr);
    assert!(
        error.contains("correlation annotation admission failed"),
        "{error}"
    );
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        previous
    );
    assert_eq!(compute_sha256(&sidecar).unwrap(), hash);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    // Dense skips annotation but still needs its own final publication claim.
    // Leave room for the earlier admitted phases while refusing the larger
    // publication claim. Use the measured phase plans rather than an obsolete
    // fixed limit when the lifecycle gains another admitted allocation.
    let preceding = db
        .list_events(1000)
        .unwrap()
        .iter()
        .filter(|event| {
            matches!(
                event.message.as_str(),
                "model preparation resources planned" | "adjustment resources planned"
            )
        })
        .map(|event| event.context["memory_bytes"].as_u64().unwrap())
        .max()
        .unwrap();
    config.resources.memory_mb = preceding.div_ceil(1024 * 1024) + 1;
    config.save(&paths.config_path).unwrap();
    let denied = command(root.path(), &arguments("dense"));
    assert!(!denied.status.success());
    assert!(
        String::from_utf8_lossy(&denied.stderr)
            .contains("correlation publication admission failed"),
        "{}",
        String::from_utf8_lossy(&denied.stderr)
    );
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        previous
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    config.resources.memory_mb = 512;
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments("dense"));
    let dense = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    assert_ne!(dense, previous);
    assert!(
        !dense
            .paths(&paths)
            .unwrap()
            .corr_project_dir(db.project_id())
            .join("edges_topk_annotated.tsv")
            .exists()
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    let unavailable = root.path().join("unavailable-pool");
    fs::write(&unavailable, "not a directory").unwrap();
    config.resources.pool_root = unavailable.display().to_string();
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments("edges:topk=5"));
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        previous
    );
}
