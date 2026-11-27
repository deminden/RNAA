//! Parent/guardian crashes must stop native work and retain kernel ownership.
#![cfg(unix)]
use crate::support::worker::Worker;
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    Fence,
    error::{Condition, condition},
    generations::GenerationStorePin,
    resources::{
        ExecutionResources, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
        ResourceReservation,
    },
    subprocess::{GuardedCommand, GuardedToolExit, GuardianLaunch, supervise_guarded},
};
use std::{
    fs::{self, File, OpenOptions, TryLockError},
    io::{BufRead, BufReader, ErrorKind, Read, Write},
    os::unix::net::{UnixListener, UnixStream},
    path::Path,
    process::{Command, Stdio},
    time::{Duration, Instant},
};
const WORKER_WAIT: Duration = Duration::from_secs(8);

struct PausedGuardian(i32);
impl Drop for PausedGuardian {
    fn drop(&mut self) {
        // A successfully stopped guardian in its private session cannot exit
        // before it is continued (this test never sends it any other signal).
        unsafe {
            libc::kill(self.0, libc::SIGCONT);
        }
    }
}
fn launcher() -> GuardianLaunch {
    GuardianLaunch {
        executable: env!("CARGO_BIN_EXE_rnaa").into(),
        arguments: vec![],
    }
}
fn resources(root: &Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.join("pool").display().to_string(),
            cpu_threads: 3,
            memory_mb: 128,
            disk_headroom_mb: 0,
            wait_seconds: 2,
        },
        ReservationOwner::new(root, "extract.test", "crash-test", Some("RUN1")),
    )
}
fn reserve_native(resources: &ExecutionResources, stage: &str) -> Result<ResourceReservation> {
    resources.reserve(
        stage,
        ResourceRequest::compute(3, 96 * 1024 * 1024),
        &rnaa_storage::Fence::never(),
    )
}

fn guarded_output(command: &GuardedCommand, proof: &File) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    let fence = Fence::never();
    let fence = fence.with_deadline(Instant::now(), Duration::from_secs(5), &|| {
        anyhow::anyhow!("guarded output did not reach EOF")
    });
    supervise_guarded(
        command,
        &launcher(),
        &[proof],
        64 * 1024 * 1024,
        Duration::from_secs(3),
        &fence,
        |chunk| {
            bytes.extend_from_slice(chunk);
            Ok(())
        },
    )?;
    Ok(bytes)
}

fn wait(ready: impl FnMut() -> bool) {
    rnaa_runtime::test_wait::until(WORKER_WAIT, "process boundary", ready);
}

fn ready_worker(listener: &UnixListener) -> (UnixStream, i32) {
    let mut stream = rnaa_storage::test_io::accept_unix(listener, WORKER_WAIT)
        .expect("worker socket connection");
    stream.set_read_timeout(Some(WORKER_WAIT)).unwrap();
    let mut pid = [0; 4];
    stream.read_exact(&mut pid).expect("worker readiness PID");
    (stream, i32::from_ne_bytes(pid))
}
fn process_state(pid: i32) -> Vec<u8> {
    let result = Command::new("ps")
        .args(["-o", "stat=", "-p", &pid.to_string()])
        .output()
        .unwrap();
    if result.status.success() {
        result.stdout
    } else {
        Vec::new()
    }
}
fn live(pid: i32) -> bool {
    let state = process_state(pid);
    !state.is_empty() && !state.starts_with(b"Z")
}
fn start(root: &Path, mode: &str) -> Worker {
    Worker(
        rnaa_runtime::test_wait::test_command(
            "guarded_subprocess_integration::workers::guardian_caller_worker",
        )
        .unwrap()
        .env("RNAA_GUARDIAN_TEST_ROOT", root)
        .env("RNAA_GUARDIAN_TEST_MODE", mode)
        .stdout(Stdio::null())
        .stderr(Stdio::from(
            File::create(root.join("worker.stderr")).unwrap(),
        ))
        .spawn()
        .unwrap(),
    )
}
fn start_ready(root: &Path, mode: &str) -> (Worker, i32, i32, Option<i32>) {
    let listener = UnixListener::bind(root.join("native.sock")).unwrap();
    let worker = start(root, mode);
    let stream = rnaa_storage::test_io::accept_unix(&listener, WORKER_WAIT)
        .expect("native readiness connection");
    stream.set_read_timeout(Some(WORKER_WAIT)).unwrap();
    let mut line = String::new();
    BufReader::new(stream).read_line(&mut line).unwrap();
    assert!(
        line.ends_with('\n'),
        "incomplete native readiness: {line:?}"
    );
    let mut pids = line.split_whitespace().map(|pid| pid.parse().unwrap());
    let (native, guardian, descendant) = (pids.next().unwrap(), pids.next().unwrap(), pids.next());
    assert!(pids.next().is_none(), "unexpected native PIDs: {line}");
    (worker, native, guardian, descendant)
}
fn pool(root: &Path) -> ResourcePool {
    ResourcePool::open(&root.join("pool")).unwrap()
}

fn released(root: &Path) {
    let pool = pool(root);
    wait(|| pool.snapshot().unwrap().reservations.is_empty());
}

#[track_caller]
fn held_lock(root: &Path, name: &str) -> File {
    let file = OpenOptions::new()
        .read(true)
        .write(true)
        .open(root.join(name))
        .unwrap();
    assert!(
        matches!(file.try_lock(), Err(TryLockError::WouldBlock)),
        "ownership was lost for {name}"
    );
    file
}
#[test]
fn normal_native_completion_and_failure_have_authenticated_outcomes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources(root.path())?;
    let held = reserve_native(&resources, "native")?;
    let proof = held.child_keepalive()?;
    let mut command = GuardedCommand::new("/bin/sh");
    command.args(["-c", "printf complete; printf diagnostic >&2"]);
    let bytes = guarded_output(&command, &proof)?;
    assert_eq!(bytes, b"complete");
    let descendant = root.path().join("inherited-writer-must-not-run");
    command = GuardedCommand::new("/bin/sh");
    command.args([
        "-c",
        "/bin/sh -c 'kill -STOP \"$$\"; printf leaked > \"$1\"' pipe-writer \"$1\" & printf started; exit 0",
        "inherited-writer",
    ]).arg(&descendant);
    assert_eq!(guarded_output(&command, &proof)?, b"started");
    assert!(!descendant.exists());
    command = GuardedCommand::new("/bin/sh");
    command.args(["-c", "printf native-failure >&2; exit 7"]);
    let error = guarded_output(&command, &proof)
        .err()
        .context("native failure was accepted")?;
    let exit = error
        .downcast_ref::<GuardedToolExit>()
        .context("missing native exit status")?;
    assert_eq!((exit.code, exit.signal), (Some(7), None));
    assert_eq!(exit.stderr, "native-failure");
    let marker = root.path().join("oversized-command-must-not-run");
    command = GuardedCommand::new("/bin/sh");
    command
        .args(["-c", "printf leaked > \"$1\"", "oversized-test"])
        .arg(&marker)
        .arg("X".repeat(65536));
    let error = guarded_output(&command, &proof)
        .err()
        .context("oversized command was admitted")?;
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(!marker.exists());
    drop(proof);
    drop(held);
    released(root.path());
    Ok(())
}

#[test]
fn stderr_flood_with_no_stdout_remains_cancellable() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources(root.path())?;
    let held = reserve_native(&resources, "stderr-flood")?;
    let proof = held.child_keepalive()?;
    let drained = root.path().join("stderr-drained");
    let mut command = GuardedCommand::new("/bin/sh");
    command
        .args([
            "-c",
            r#"i=0
        while [ "$i" -lt 16000 ]; do
            printf 'diagnostic line with enough bytes to fill the pipe repeatedly\n' >&2
            i=$((i + 1))
        done
        printf drained > "$1"
        kill -STOP "$$""#,
            "stderr-flood",
        ])
        .arg(&drained);
    let deadline = Duration::from_secs(5);
    let start = Instant::now();
    let error = supervise_guarded(
        &command,
        &launcher(),
        &[&proof],
        64 * 1024 * 1024,
        deadline,
        &Fence::unthrottled(&|| {
            if drained.exists() {
                return Err(Condition::Cancelled.into());
            }
            anyhow::ensure!(
                start.elapsed() < deadline,
                "supervisor did not drain stderr"
            );
            Ok(())
        }),
        |_| Ok(()),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled), "{error:#}");
    drop(proof);
    drop(held);
    released(root.path());
    Ok(())
}
#[test]
fn parent_sigkill_stops_silent_native_work_and_releases_ownership() {
    let root = tempfile::tempdir().unwrap();
    let (mut worker, native, guardian, _) = start_ready(root.path(), "silent");
    assert!(live(native) && live(guardian));
    assert_eq!(pool(root.path()).snapshot().unwrap().reservations.len(), 1);
    worker.terminate();
    wait(|| !live(native) && !live(guardian));
    released(root.path());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn killed_parent_keeps_capacity_and_maintenance_pin_until_stopped_guardian_exits() {
    let root = tempfile::tempdir().unwrap();
    let (mut worker, native, guardian, _) = start_ready(root.path(), "silent");
    unsafe {
        assert_eq!(libc::kill(guardian, libc::SIGSTOP), 0);
    }
    let paused = PausedGuardian(guardian);
    wait(|| process_state(guardian).starts_with(b"T"));
    worker.terminate();
    assert_eq!(pool(root.path()).snapshot().unwrap().reservations.len(), 1);
    let pin = held_lock(root.path(), ".rnaa-locks/generation-store.lock");
    drop(paused);
    wait(|| !live(native) && !live(guardian));
    released(root.path());
    wait(|| pin.try_lock().is_ok());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn guardian_sigkill_cannot_leave_an_active_native_process_or_false_success() {
    let root = tempfile::tempdir().unwrap();
    let (mut worker, native, guardian, _) = start_ready(root.path(), "silent");
    unsafe {
        assert_eq!(libc::kill(guardian, libc::SIGKILL), 0);
    }
    wait(|| worker.0.try_wait().unwrap().is_some());
    wait(|| !live(native));
    released(root.path());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn parent_death_during_streaming_prevents_late_writes() {
    use std::os::unix::fs::OpenOptionsExt;
    let root = tempfile::tempdir().unwrap();
    let (mut worker, native, guardian, descendant) = start_ready(root.path(), "stream");
    let descendant = descendant.unwrap();
    assert!(live(descendant));
    let mut trigger = None;
    wait(|| {
        trigger = OpenOptions::new()
            .write(true)
            .custom_flags(libc::O_NONBLOCK)
            .open(root.path().join("trigger"))
            .ok();
        trigger.is_some()
    });
    worker.terminate();
    wait(|| !live(native) && !live(guardian) && !live(descendant));
    released(root.path());
    assert_eq!(
        trigger
            .unwrap()
            .write_all(b"after shutdown\n")
            .unwrap_err()
            .kind(),
        ErrorKind::BrokenPipe
    );
    assert!(!root.path().join("late").exists());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn guardian_deadline_and_memory_refusal_stop_native_work() {
    for mode in ["deadline", "memory"] {
        let root = tempfile::tempdir().unwrap();
        let mut worker = start(root.path(), mode);
        wait(|| worker.0.try_wait().unwrap().is_some());
        released(root.path());
        assert!(!root.path().join("accepted").exists());
        let (failure, message): (Option<Condition>, String) =
            serde_json::from_slice(&fs::read(root.path().join("error")).unwrap()).unwrap();
        assert_eq!(
            failure,
            Some(Condition::ResourceRefused),
            "{mode}: {message}"
        );
    }
}

#[test]
fn double_supervisor_death_retains_native_capacity_and_cleanup_pin() {
    for mode in ["silent", "closedstdio"] {
        let root = tempfile::tempdir().unwrap();
        let (mut worker, native, guardian, _) = start_ready(root.path(), mode);
        unsafe {
            assert_eq!(libc::kill(native, libc::SIGSTOP), 0);
            assert_eq!(libc::kill(worker.0.id() as i32, libc::SIGSTOP), 0);
        }
        let paused = PausedGuardian(native);
        wait(|| process_state(native).starts_with(b"T"));
        unsafe {
            assert_eq!(libc::kill(guardian, libc::SIGKILL), 0);
        }
        wait(|| !live(guardian));
        worker.terminate();
        let pool = pool(root.path());
        assert_eq!(
            pool.snapshot().unwrap().reservations.len(),
            1,
            "native alone must still own capacity"
        );
        let pin = held_lock(root.path(), ".rnaa-locks/generation-store.lock");
        let extra = (mode == "closedstdio").then(|| held_lock(root.path(), "stdio-owner.lock"));
        // The stopped native PID remains live/reserved. Explicitly terminate this
        // deliberate double-supervisor-failure case; no guardian remains to do so.
        unsafe {
            assert_eq!(libc::kill(native, libc::SIGKILL), 0);
        }
        std::mem::forget(paused);
        wait(|| !live(native));
        released(root.path());
        wait(|| pin.try_lock().is_ok());
        if let Some(file) = extra {
            wait(|| file.try_lock().is_ok());
        }
    }
}
#[test]
fn guarded_cancellation_and_backpressure_deadline_stop_native_work() -> Result<()> {
    use rnaa_storage::error::{Condition, condition, tag};
    use std::sync::atomic::{AtomicBool, Ordering};
    for cancel in [true, false] {
        let root = tempfile::tempdir()?;
        let resources = resources(root.path())?;
        let held = reserve_native(&resources, "native")?;
        let proof = held.child_keepalive()?;
        let cancelled = AtomicBool::new(false);
        let mut first = true;
        let marker = root.path().join("native.pid");
        let mut command = GuardedCommand::new("/bin/sh");
        command.args([
            "-c",
            "printf '%s\\n' \"$$\" > \"$1\"; while :; do printf streaming; printf diagnostic >&2; done",
            "guarded-output",
        ]).arg(&marker);
        let result = supervise_guarded(
            &command,
            &launcher(),
            &[&proof],
            64 * 1024 * 1024,
            Duration::from_secs(1),
            &rnaa_storage::Fence::unthrottled(&|| {
                if cancelled.load(Ordering::SeqCst) {
                    return Err(tag(
                        anyhow::anyhow!("cancelled guarded output"),
                        Condition::Cancelled,
                    ));
                }
                Ok(())
            }),
            |_| {
                if first {
                    first = false;
                    if cancel {
                        cancelled.store(true, Ordering::SeqCst);
                    } else {
                        // Keep consuming paused until the deadline actually
                        // terminates the native process.
                        let pid = fs::read_to_string(&marker)?.trim().parse()?;
                        wait(|| !live(pid));
                    }
                }
                Ok(())
            },
        );
        let error = result
            .err()
            .context("guarded output unexpectedly succeeded")?;
        assert!(!first, "guarded test never consumed output: {error:#}");
        let expected = if cancel {
            Condition::Cancelled
        } else {
            Condition::ResourceRefused
        };
        assert_eq!(condition(&error), Some(expected), "{error:#}");
        drop(proof);
        drop(held);
        released(root.path());
    }
    Ok(())
}

#[test]
fn parent_death_before_guardian_dispatch_never_starts_native_work() {
    let root = tempfile::tempdir().unwrap();
    let handoff = UnixListener::bind(root.path().join("guardian.sock")).unwrap();
    let mut worker = start(root.path(), "handoff");
    let (mut handoff, guardian) = ready_worker(&handoff);
    worker.terminate();
    assert_eq!(pool(root.path()).snapshot().unwrap().reservations.len(), 1);
    handoff.write_all(b"!").unwrap();
    wait(|| !live(guardian));
    released(root.path());
    assert!(!root.path().join("native.ready").exists());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn concurrent_fork_cannot_hide_parent_death_by_holding_a_lifeline_copy() {
    let root = tempfile::tempdir().unwrap();
    let release = UnixListener::bind(root.path().join("release-foreign.sock")).unwrap();
    let (mut worker, native, guardian, _) = start_ready(root.path(), "forkcopy");
    let (release_foreign, foreign) = ready_worker(&release);
    worker.terminate();
    wait(|| !live(native) && !live(guardian));
    assert!(
        live(foreign),
        "the concurrent pre-exec fork must still hold its inherited descriptors"
    );
    assert_eq!(pool(root.path()).snapshot().unwrap().reservations.len(), 1);
    drop(release_foreign);
    wait(|| !live(foreign));
    released(root.path());
    assert!(!root.path().join("accepted").exists());
}

#[test]
fn short_tool_exit_does_not_turn_a_transient_rss_race_into_failure() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources(root.path())?;
    let held = reserve_native(&resources, "short-tools")?;
    let proof = held.child_keepalive()?;
    for _ in 0..32 {
        let mut command = GuardedCommand::new("/bin/sh");
        command.args(["-c", "printf complete"]);
        let bytes = guarded_output(&command, &proof)?;
        assert_eq!(bytes, b"complete");
    }
    drop(proof);
    drop(held);
    released(root.path());
    Ok(())
}

#[test]
fn closed_stdio_does_not_alias_guardian_transport_or_native_ownership() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "closed_complete");
    wait(|| worker.0.try_wait().unwrap().is_some());
    assert!(
        root.path().join("accepted").exists(),
        "{}",
        fs::read_to_string(root.path().join("error")).unwrap_or_default()
    );
    assert_eq!(fs::read(root.path().join("received")).unwrap(), b"complete");
    released(root.path());
}
#[path = "guarded_subprocess/workers.rs"]
mod workers;
