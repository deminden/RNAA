//! Shared harness for tests that drive `rnaa` as a child process (WP5.2).
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    resources::{Admission, ReservationOwner, ResourcePool, ResourceRequest, ResourceReservation},
};
use std::{
    fs,
    path::Path,
    process::{Child, Command, ExitStatus, Stdio},
    time::{Duration, Instant},
};

/// `deseq2 --design "~ condition" --contrast condition B A`.
pub const DESEQ2_B_VS_A: [&str; 7] = [
    "deseq2",
    "--design",
    "~ condition",
    "--contrast",
    "condition",
    "B",
    "A",
];

/// Unadjusted correlation of a gene set into the given output.
pub fn corr_unadjusted<'a>(geneset: &'a str, out: &'a str) -> [&'a str; 7] {
    [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        geneset,
        "--out",
        out,
    ]
}

const DEADLINE: Duration = Duration::from_secs(15);

/// A child `rnaa` process that is killed and reaped when dropped.
pub struct Worker(pub Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
impl Worker {
    /// Start `rnaa --root ROOT ARGS` with info logging and discarded output.
    pub fn spawn(root: &Path, args: &[&str]) -> Self {
        Self(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root)
                .args(args)
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()
                .unwrap(),
        )
    }
    pub fn assert_running(&mut self, what: &str) {
        assert!(self.0.try_wait().unwrap().is_none(), "{what}");
    }
    /// Wait (bounded) for the process to exit.
    pub fn wait_exit(&mut self, what: &str) -> ExitStatus {
        let start = Instant::now();
        loop {
            if let Some(status) = self.0.try_wait().unwrap() {
                return status;
            }
            assert!(start.elapsed() < DEADLINE, "{what}");
            rnaa_runtime::test_wait::poll();
        }
    }
}

/// Wait (bounded) until `worker` has a RUNNING attempt for `stage` and `ready`
/// holds; returns the attempt id.
pub fn running_attempt(
    db: &Database,
    stage: &str,
    worker: &mut Worker,
    ready: impl Fn() -> bool,
    what: &str,
) -> String {
    let start = Instant::now();
    loop {
        let job = db
            .list_job_attempts(100)
            .unwrap()
            .into_iter()
            .find(|job| job.stage == stage && job.state == "RUNNING");
        if let Some(job) = job
            && ready()
        {
            return job.attempt_id;
        }
        worker.assert_running(&format!("{stage} exited before: {what}"));
        assert!(start.elapsed() < DEADLINE, "{stage} did not reach: {what}");
        rnaa_runtime::test_wait::poll();
    }
}

/// Wait (bounded) until `stage` is RUNNING and its log at `log` shows `phase`
/// waiting for shared capacity; returns the attempt id.
pub fn waiting_for_capacity(
    db: &Database,
    log: &Path,
    stage: &str,
    phase: &str,
    worker: &mut Worker,
) -> String {
    running_attempt(
        db,
        stage,
        worker,
        || {
            fs::read_to_string(log)
                .unwrap_or_default()
                .lines()
                .any(|line| {
                    line.contains(phase) && line.contains("waiting for shared resource capacity")
                })
        },
        &format!("{phase} waiting for capacity"),
    )
}

/// Point the project at a private resource pool with these limits.
pub fn private_pool(
    paths: &ProjectPaths,
    root: &Path,
    cpu_threads: u64,
    memory_mb: u64,
) -> (ProjectConfig, ResourcePool) {
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("private-pool");
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.cpu_threads = cpu_threads;
    config.resources.memory_mb = memory_mb;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&paths.config_path).unwrap();
    (config, ResourcePool::open(&pool_root).unwrap())
}

/// Take `request` from the pool as an external blocker; panics on contention.
pub fn block(
    pool: &ResourcePool,
    config: &ProjectConfig,
    root: &Path,
    request: ResourceRequest,
) -> ResourceReservation {
    match pool
        .try_reserve(
            config.resources.limits().unwrap(),
            ReservationOwner {
                project_root: root.into(),
                attempt_id: "external-blocker".into(),
                stage: "test.blocker".into(),
                run_accession: None,
            },
            request,
        )
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected contention"),
    }
}
