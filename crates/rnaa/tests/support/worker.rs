//! Shared harness for tests that drive `rnaa` as a child process (WP5.2).
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths,
    resources::{
        Admission, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
        ResourceReservation,
    },
};
use std::{
    fs,
    io::{BufRead, BufReader, Read, Seek, Write},
    path::{Path, PathBuf},
    process::{Child, Command, ExitStatus, Output, Stdio},
    sync::mpsc::{self, Receiver},
    thread,
    time::Duration,
};

/// `deseq2 --design "~ condition" --contrast condition B A`.
pub const DESEQ2_B_VS_A: [&str; 7] = super::commands::condition_contrast("~ condition", "B", "A");

const DEADLINE: Duration = Duration::from_secs(15);

pub fn competing_project_roots(root: &Path) -> [PathBuf; 2] {
    ["a", "b"].map(|name| {
        let path = root.join(name);
        fs::create_dir(&path).unwrap();
        path
    })
}

/// A child `rnaa` process that is killed and reaped when dropped.
pub struct Worker(pub Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
impl Worker {
    pub fn terminate(&mut self) {
        self.0.kill().expect("kill test worker");
        self.0.wait().expect("reap test worker");
    }

    /// Capture both streams under the project root for admission diagnostics.
    pub fn record(root: &Path, command: &mut Command) -> Self {
        Self(
            command
                .env("RUST_LOG", "info")
                .stdout(fs::File::create(root.join("worker.stdout")).unwrap())
                .stderr(fs::File::create(root.join("worker.stderr")).unwrap())
                .spawn()
                .unwrap(),
        )
    }

    pub fn spawn_with_stderr(root: &Path, args: &[&str], stderr: &Path) -> Self {
        Self(
            crate::support::commands::root_command(root)
                .args(args)
                .stdout(Stdio::null())
                .stderr(fs::File::create(stderr).unwrap())
                .spawn()
                .unwrap(),
        )
    }

    pub fn assert_running(&mut self, what: &str) {
        assert!(self.0.try_wait().unwrap().is_none(), "{what}");
    }
    /// Wait (bounded) for the process to exit.
    pub fn wait_exit(&mut self, what: &str) -> ExitStatus {
        self.wait_exit_with(DEADLINE, || what.to_owned())
    }

    #[track_caller]
    pub fn assert_success(&mut self, root: &Path, what: &str) {
        let status = self.wait_exit_with(Duration::from_secs(30), || worker_failure(root, what));
        assert!(status.success(), "{}", worker_failure(root, what));
    }

    #[track_caller]
    pub fn wait_exit_with(
        &mut self,
        timeout: Duration,
        diagnostic: impl FnOnce() -> String,
    ) -> ExitStatus {
        rnaa_runtime::test_wait::until_some(timeout, diagnostic, || self.0.try_wait().unwrap())
    }
}

fn worker_failure(root: &Path, what: &str) -> String {
    format!(
        "{what}: {}",
        fs::read_to_string(root.join("worker.stderr")).unwrap_or_default()
    )
}

/// Drain both output streams to files so concurrent workers cannot fill a pipe.
pub struct CapturedWorker(Worker, [fs::File; 2]);

impl CapturedWorker {
    pub fn start(command: &mut Command) -> Self {
        let files: [fs::File; 2] = std::array::from_fn(|_| tempfile::tempfile().unwrap());
        let child = command
            .stdout(files[0].try_clone().unwrap())
            .stderr(files[1].try_clone().unwrap())
            .spawn()
            .unwrap();
        Self(Worker(child), files)
    }

    pub fn finish(mut self) -> Output {
        let status = self.0.wait_exit("captured worker did not exit");
        let [stdout, stderr] = self.1.map(|mut file| {
            let mut bytes = Vec::new();
            file.rewind().unwrap();
            file.read_to_end(&mut bytes).unwrap();
            bytes
        });
        Output {
            status,
            stdout,
            stderr,
        }
    }
}

pub struct ObservedWorker {
    pub process: Worker,
    ready: Receiver<()>,
    stderr: std::path::PathBuf,
}

impl ObservedWorker {
    /// Signal each trace boundary in order and keep draining stderr to its log.
    pub fn start(root: &Path, name: &str, command: &mut Command, boundaries: &[&[&str]]) -> Self {
        if command.get_envs().all(|(name, _)| name != "RUST_LOG") {
            command.env("RUST_LOG", "info");
        }
        let boundaries: Vec<Vec<String>> = boundaries
            .iter()
            .map(|fragments| {
                fragments
                    .iter()
                    .map(|&fragment| fragment.to_owned())
                    .collect()
            })
            .collect();
        let stderr = root.join(format!("{name}.stderr"));
        let mut log = fs::File::create(&stderr).unwrap();
        let mut child = command
            .args(["--log-file", "/dev/stderr"])
            .stdout(fs::File::create(root.join(format!("{name}.stdout"))).unwrap())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let reader = BufReader::new(child.stderr.take().unwrap());
        let (send, ready) = mpsc::channel();
        thread::spawn(move || {
            let mut expected = boundaries.into_iter().peekable();
            for line in reader.lines().map_while(Result::ok) {
                writeln!(log, "{line}").unwrap();
                if expected.peek().is_some_and(|fragments| {
                    fragments.iter().all(|fragment| line.contains(fragment))
                }) {
                    let _ = expected.next();
                    let _ = send.send(());
                }
            }
        });
        Self {
            process: Worker(child),
            ready,
            stderr,
        }
    }

    #[track_caller]
    pub fn wait(&self, timeout: Duration, description: &str) {
        self.ready
            .recv_timeout(timeout)
            .unwrap_or_else(|error| panic!("{description}: {error}\n{}", self.diagnostics()));
    }

    pub fn finish(&mut self, timeout: Duration) -> ExitStatus {
        let stderr = &self.stderr;
        self.process.wait_exit_with(timeout, || {
            format!(
                "worker did not exit: {}\n{}",
                stderr.display(),
                fs::read_to_string(stderr).unwrap_or_default()
            )
        })
    }

    pub fn diagnostics(&self) -> String {
        fs::read_to_string(&self.stderr).unwrap_or_default()
    }

    #[track_caller]
    pub fn assert_status(&mut self, timeout: Duration, success: bool) {
        assert_eq!(
            self.finish(timeout).success(),
            success,
            "{}",
            self.diagnostics()
        );
    }
}

/// Cancel one of two commands waiting for the same external reservation.
pub fn cancel_waiting_peer(
    [
        (left_root, left_db, mut left),
        (right_root, right_db, mut right),
    ]: [(&Path, &Database, Command); 2],
    stage: &str,
    message: &str,
    pool: &ResourcePool,
    held: ResourceReservation,
    observe_waiting: impl FnOnce(),
) {
    let timeout = Duration::from_secs(40);
    let mut left = ObservedWorker::start(left_root, "worker", &mut left, &[&[message]]);
    let mut right = ObservedWorker::start(right_root, "worker", &mut right, &[&[message]]);
    left.wait(DEADLINE, message);
    right.wait(DEADLINE, message);
    let attempt = super::catalog::running_attempt_id(left_db, stage).unwrap();
    assert!(super::catalog::running_attempt_id(right_db, stage).is_some());
    assert_only_reservation(pool, &held);
    observe_waiting();
    assert!(left_db.cancel_job(&attempt).unwrap());
    assert!(!left.finish(timeout).success());
    assert_only_reservation(pool, &held);
    drop(held);
    assert!(
        right.finish(timeout).success(),
        "stderr and trace: {}\nattempts: {}",
        right.diagnostics(),
        serde_json::to_string_pretty(&right_db.list_job_attempts(100).unwrap()).unwrap()
    );
}

/// Reap concurrent workers within one deadline and print the failing worker's log.
pub fn finish_workers<const N: usize>(
    workers: &mut [Worker],
    roots: [&Path; N],
    timeout: Duration,
    description: &str,
) {
    assert_eq!(workers.len(), N);
    let mut finished = [false; N];
    rnaa_runtime::test_wait::until(timeout, description, || {
        for ((worker, complete), root) in workers.iter_mut().zip(&mut finished).zip(roots) {
            if !*complete && let Some(status) = worker.0.try_wait().unwrap() {
                assert!(
                    status.success(),
                    "worker in {} failed: {}",
                    root.display(),
                    fs::read_to_string(root.join("worker.stderr")).unwrap()
                );
                *complete = true;
            }
        }
        finished.iter().all(|complete| *complete)
    });
}

#[track_caller]
pub fn assert_empty_pool(path: &Path) {
    assert_no_reservations(&ResourcePool::open(path).unwrap());
}

#[track_caller]
pub fn assert_no_reservations(pool: &ResourcePool) {
    let active = pool.snapshot().unwrap().reservations;
    assert!(
        active.is_empty(),
        "active reservations in {}: {active:?}",
        pool.root().display()
    );
}

#[track_caller]
pub fn assert_only_reservation(pool: &ResourcePool, held: &ResourceReservation) {
    let usage = pool.snapshot().unwrap();
    assert_eq!(
        usage.reservations.as_slice(),
        std::slice::from_ref(held.snapshot())
    );
    assert_eq!(usage.cpu_threads, held.snapshot().requested.cpu_threads);
    assert_eq!(usage.memory_bytes, held.snapshot().requested.memory_bytes);
}

/// Return a running attempt after the bounded readiness check succeeds.
pub fn running_attempt_when(
    db: &Database,
    stage: &str,
    worker: &mut Worker,
    timeout: Duration,
    ready: impl Fn(&str) -> bool,
    what: &str,
) -> String {
    rnaa_runtime::test_wait::until_some(
        timeout,
        || format!("{stage} did not reach: {what}"),
        || {
            let attempt =
                super::catalog::running_attempt_id(db, stage).filter(|attempt| ready(attempt));
            if attempt.is_none() {
                worker.assert_running(&format!("{stage} exited before: {what}"));
            }
            attempt
        },
    )
}

/// Start a worker and return its attempt after `phase` is denied capacity.
pub fn waiting_for_capacity(
    db: &Database,
    root: &Path,
    stage: &str,
    phase: &str,
    command: &mut Command,
) -> (Worker, String) {
    let worker = ObservedWorker::start(
        root,
        "worker",
        command,
        &[&[phase, "waiting for shared resource capacity"]],
    );
    worker.wait(Duration::from_secs(20), &format!("{phase} capacity wait"));
    let attempt = super::catalog::running_attempt_id(db, stage)
        .expect("capacity wait has no running attempt");
    (worker.process, attempt)
}

/// Cancel the blocked job, or change its input and release capacity for revalidation.
pub fn fail_capacity_wait(
    (mut worker, attempt): (Worker, String),
    (db, pool): (&Database, &ResourcePool),
    held: ResourceReservation,
    metrics: &Path,
    change: Option<impl FnOnce()>,
) {
    use rnaa_storage::error::Condition;
    assert_only_reservation(pool, &held);
    let (expected, held) = if let Some(change) = change {
        change();
        drop(held);
        (Condition::InputChanged, None)
    } else {
        assert!(db.cancel_job(&attempt).unwrap());
        (Condition::Cancelled, Some(held))
    };
    let status = worker.wait_exit_with(Duration::from_secs(30), || {
        worker_failure(metrics.parent().unwrap(), "capacity worker did not stop")
    });
    super::commands::assert_failure_condition(status, metrics, expected);
    if let Some(held) = &held {
        assert_only_reservation(pool, held);
    }
    drop(held);
    assert_no_reservations(pool);
}

/// Observe denied capacity for a measured CLI command and exercise failure there.
pub fn fail_command_at_capacity_wait(
    (db, pool): (&Database, &ResourcePool),
    (root, metrics): (&Path, &Path),
    phase: &str,
    args: &[&str],
    held: ResourceReservation,
    change: Option<impl FnOnce()>,
) {
    let waiting = waiting_for_capacity(
        db,
        root,
        args[0],
        phase,
        super::commands::measured_command(root, metrics).args(args),
    );
    fail_capacity_wait(waiting, (db, pool), held, metrics, change);
}

/// Resource limits used by subprocess fixtures with explicit capacity and timeout.
pub fn test_resources(
    pool: &Path,
    cpu_threads: u64,
    memory_mb: u64,
    wait_seconds: u64,
) -> ResourceConfig {
    ResourceConfig {
        pool_root: pool.display().to_string(),
        cpu_threads,
        memory_mb,
        disk_headroom_mb: 0,
        wait_seconds,
    }
}

pub fn configure_resources(
    paths: &ProjectPaths,
    db: &Database,
    resources: ResourceConfig,
) -> ProjectConfig {
    super::project::configure_project(paths, db, |config| config.resources = resources)
}

/// Point the project at a private resource pool with these limits.
pub fn private_pool(
    paths: &ProjectPaths,
    root: &Path,
    cpu_threads: u64,
    memory_mb: u64,
) -> (ProjectConfig, ResourcePool) {
    let pool_root = root.join("private-pool");
    let config = super::project::edit_project_config(paths, |config| {
        config.resources = test_resources(&pool_root, cpu_threads, memory_mb, 20);
    });
    (config, ResourcePool::open(&pool_root).unwrap())
}

pub fn block_single_cpu(
    pool: &ResourcePool,
    config: &ProjectConfig,
    root: &Path,
) -> ResourceReservation {
    block_as(
        pool,
        config,
        root,
        "outside",
        "test.blocker",
        ResourceRequest::compute(1, 0),
    )
}

pub fn block_memory(
    pool: &ResourcePool,
    config: &ProjectConfig,
    root: &Path,
    memory_bytes: u64,
) -> ResourceReservation {
    block_as(
        pool,
        config,
        root,
        "blocker",
        "test.memory",
        ResourceRequest::compute(0, memory_bytes),
    )
}

/// Take `request` from the pool as an external blocker; panics on contention.
pub fn block(
    pool: &ResourcePool,
    config: &ProjectConfig,
    root: &Path,
    request: ResourceRequest,
) -> ResourceReservation {
    block_as(
        pool,
        config,
        root,
        "external-blocker",
        "test.blocker",
        request,
    )
}

#[track_caller]
pub fn block_as(
    pool: &ResourcePool,
    config: &ProjectConfig,
    root: &Path,
    attempt: &str,
    stage: &str,
    request: ResourceRequest,
) -> ResourceReservation {
    match pool
        .try_reserve(
            config.resources.limits().unwrap(),
            ReservationOwner::new(root, stage, attempt, None),
            request,
        )
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected contention"),
    }
}
