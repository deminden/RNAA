//! Actual command ownership, cancellation and real-lease continuation.
use super::*;
use std::{
    process::{Child, Command, Stdio},
    thread,
    time::{Duration, Instant},
};

struct Worker {
    child: Child,
    log: std::path::PathBuf,
    trace: std::path::PathBuf,
}
impl Worker {
    fn spawn(f: &Fixture, label: &str) -> Self {
        let log = f.root().join(format!("{label}.log"));
        let trace = f.root().join(format!("{label}.trace"));
        let file = fs::File::create(&log).unwrap();
        let child = Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(f.root())
            .arg("--log-file")
            .arg(&trace)
            .arg("quant")
            .env("RUST_LOG", "info")
            .stdout(Stdio::from(file.try_clone().unwrap()))
            .stderr(Stdio::from(file))
            .spawn()
            .unwrap();
        Self { child, log, trace }
    }
    fn finish(&mut self, ok: bool) {
        let start = Instant::now();
        loop {
            if let Some(status) = self.child.try_wait().unwrap() {
                assert_eq!(
                    status.success(),
                    ok,
                    "{}",
                    fs::read_to_string(&self.log).unwrap()
                );
                return;
            }
            assert!(
                start.elapsed() < Duration::from_secs(100),
                "{}",
                fs::read_to_string(&self.log).unwrap()
            );
            thread::sleep(Duration::from_millis(20));
        }
    }
}
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}
fn wait(mut ready: impl FnMut() -> bool, seconds: u64) {
    let start = Instant::now();
    while !ready() {
        assert!(
            start.elapsed() < Duration::from_secs(seconds),
            "controlled SRA boundary timed out"
        );
        thread::sleep(Duration::from_millis(10));
    }
}
fn quote(path: &Path) -> String {
    format!("'{}'", path.display().to_string().replace('\'', "'\\''"))
}
fn block(f: &Fixture) -> (std::path::PathBuf, std::path::PathBuf) {
    f.configure(|config| {
        config.extract.timeout_seconds = 90;
        config.resources.cpu_threads = 4;
        config.resources.wait_seconds = 10;
    });
    let marker = f.root().join("native-started");
    let release = f.root().join("release-native");
    let script=fs::read_to_string(f.tool()).unwrap().replace("dump) for last do :; done; /bin/cat \"$last\";;",&format!(
        "dump) for last do :; done; if [ -e {} ]; then /bin/cat \"$last\"; else /usr/bin/head -n 4 \"$last\"; printf started > {}; while [ ! -e {} ]; do /bin/sleep 0.02; done; /usr/bin/tail -n +5 \"$last\"; fi;;",quote(&release),quote(&marker),quote(&release)));
    fs::write(f.tool(), script).unwrap();
    (marker, release)
}

#[test]
fn killed_extraction_resumes_after_the_real_lease_while_an_independent_run_finishes() {
    let f = Fixture::new(false);
    let (marker, release) = block(&f);
    let mut first = Worker::spawn(&f, "first-owner");
    wait(|| marker.exists(), 30);
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.stage, "extract");
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45000);
    first.child.kill().unwrap();
    first.child.wait().unwrap();
    let pool = rnaa_core::resources::ResourcePool::open(Path::new(
        &ProjectConfig::load(&f.paths.config_path)
            .unwrap()
            .resources
            .pool_root,
    ))
    .unwrap();
    wait(|| pool.snapshot().unwrap().reservations.is_empty(), 5);
    fs::write(&release, b"allow complete retry").unwrap();
    f.add_ready_fastq();
    let mut second = Worker::spawn(&f, "restarted-owner");
    wait(
        || f.db.get_run("READY").unwrap().unwrap().state == RunState::QuantDone,
        30,
    );
    assert!(second.child.try_wait().unwrap().is_none());
    assert_eq!(
        f.db.list_job_attempts(50)
            .unwrap()
            .iter()
            .filter(|job| job.stage == "extract")
            .count(),
        1
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
    second.finish(true);
    let attempts =
        f.db.list_job_attempts(50)
            .unwrap()
            .into_iter()
            .filter(|job| job.stage == "extract")
            .collect::<Vec<_>>();
    assert_eq!(attempts.len(), 2);
    assert_eq!(attempts[0].state, "SUCCEEDED");
    assert_eq!(attempts[1].state, "INTERRUPTED");
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert!(
        f.db.verify_generation_head(&f.head(OutputGroup::Quant))
            .unwrap()
    );
    let mut report =
        f.db.unpublished_generation_gc(rnaa_core::generations::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })
        .unwrap();
    wait(
        || {
            if report.busy {
                report =
                    f.db.unpublished_generation_gc(rnaa_core::generations::GenerationGcOptions {
                        apply: false,
                        purge_expired: false,
                        trash_days: 7,
                    })
                    .unwrap();
            }
            !report.busy
        },
        3,
    );
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries.len(), 1);
    assert_eq!(report.entries[0].state, "ABANDONED");
}

#[test]
fn another_command_does_not_retry_a_live_extraction_that_is_cancelled() {
    let f = Fixture::new(false);
    let (marker, _release) = block(&f);
    let mut first = Worker::spawn(&f, "cancelled-owner");
    wait(|| marker.exists(), 30);
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    let mut second = Worker::spawn(&f, "observer");
    wait(
        || {
            f.db.list_events(100).unwrap().iter().any(|event| {
                event.message == "waiting for existing extraction owner"
                    && event.context["attempt_id"] == attempt.attempt_id
            })
        },
        30,
    );
    assert!(f.db.cancel_job(&attempt.attempt_id).unwrap());
    first.finish(false);
    second.finish(false);
    assert_eq!(
        f.db.list_job_attempts(100)
            .unwrap()
            .iter()
            .filter(|job| job.stage == "extract")
            .count(),
        1
    );
    assert_eq!(
        f.db.latest_run_job("RUN1").unwrap().unwrap().state,
        "CANCELLED"
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
    assert!(
        f.db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .is_none()
    );
}

#[test]
fn source_layout_or_executable_policy_changes_during_decoding_cannot_publish_stale_reads() {
    for change_layout in [false, true] {
        let f = Fixture::new(false);
        f.quant();
        let counts = f.head(OutputGroup::Quant);
        let extraction = f.head(OutputGroup::Extract);
        let (marker, release) = block(&f);
        let mut worker = Worker::spawn(&f, "changed-source");
        wait(|| marker.exists(), 30);
        if change_layout {
            let mut run = f.db.get_run("RUN1").unwrap().unwrap();
            run.library_layout = LibraryLayout::Paired;
            f.db.upsert_run(&run).unwrap();
        } else {
            f.configure(|config| {
                config.extract.executable = f.root().join("different-tool").display().to_string()
            });
        }
        fs::write(release, b"finish obsolete input").unwrap();
        worker.finish(false);
        assert_eq!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        assert!(f.db.verify_generation_head(&counts).unwrap());
    }
}

#[test]
fn three_processes_wait_without_retained_metadata_then_share_one_extraction_envelope() {
    use rnaa_core::resources::{ExecutionResources, ReservationOwner, ResourceRequest};
    let shared = tempfile::tempdir().unwrap();
    let pool_path = shared.path().join("pool");
    let fixtures: Vec<_> = (0..3).map(|_| Fixture::new(false)).collect();
    for f in &fixtures {
        f.configure(|config| {
            config.resources.pool_root = pool_path.display().to_string();
            config.resources.wait_seconds = 60;
        });
        success(f.root(), &["refs", "prepare"]);
    }
    let config = ProjectConfig::load(&fixtures[0].paths.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: shared.path().into(),
            attempt_id: "controlled-contention".into(),
            stage: "test-gate".into(),
            run_accession: None,
        },
    )
    .unwrap();
    // Leave enough CPU for every inspection/cache miss, but prevent fresh
    // three-CPU execution. All three commands must reach the same bundle wait.
    let gate = resources
        .reserve(
            "hold",
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
            &|| Ok(()),
        )
        .unwrap();
    let mut workers: Vec<_> = fixtures
        .iter()
        .map(|f| Worker::spawn(f, "contention"))
        .collect();
    let started = Instant::now();
    loop {
        if workers.iter().zip(&fixtures).all(|(worker, f)| {
            fs::read_to_string(&worker.trace)
                .unwrap_or_default()
                .contains("waiting for shared resource bundle")
                && f.db.get_run("RUN1").unwrap().unwrap().state == RunState::ExtractRunning
        }) {
            break;
        }
        assert!(
            started.elapsed() < Duration::from_secs(30),
            "workers did not reach extraction bundle admission:\n{}",
            workers
                .iter()
                .map(|worker| format!(
                    "{}\n{}",
                    fs::read_to_string(&worker.log).unwrap(),
                    fs::read_to_string(&worker.trace).unwrap_or_default()
                ))
                .collect::<Vec<_>>()
                .join("\n")
        );
        thread::sleep(Duration::from_millis(10));
    }
    let waiting = resources.pool().snapshot().unwrap();
    assert_eq!(
        waiting.reservations.len(),
        1,
        "waiting commands retained claims: {waiting:?}"
    );
    assert_eq!(waiting.memory_bytes, 0);
    drop(gate);
    for worker in &mut workers {
        worker.finish(true);
    }
    for f in &fixtures {
        assert_eq!(
            f.db.get_run("RUN1").unwrap().unwrap().state,
            RunState::QuantDone
        );
        assert!(
            f.db.verify_generation_head(&f.head(OutputGroup::Extract))
                .unwrap()
        );
        assert!(
            f.db.verify_generation_head(&f.head(OutputGroup::Quant))
                .unwrap()
        );
        assert_eq!(
            f.db.list_job_attempts(100)
                .unwrap()
                .iter()
                .filter(|job| job.stage == "extract")
                .count(),
            1
        );
    }
    wait(
        || resources.pool().snapshot().unwrap().reservations.is_empty(),
        5,
    );
}
