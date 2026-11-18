//! Parent/guardian crashes must stop native work and retain kernel ownership.
#![cfg(unix)]
use anyhow::{Context, Result, bail};
use rnaa_core::{
    generations::GenerationStorePin,
    resources::{
        ExecutionResources, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
    },
    subprocess::{GuardedCommand, GuardianLaunch, supervise_guarded},
};
use std::{
    fs::{self, File, OpenOptions, TryLockError},
    path::Path,
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};
struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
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
        ReservationOwner {
            project_root: root.into(),
            attempt_id: "crash-test".into(),
            stage: "extract.test".into(),
            run_accession: Some("RUN1".into()),
        },
    )
}
fn wait(mut ready: impl FnMut() -> bool) {
    let start = Instant::now();
    while !ready() {
        assert!(
            start.elapsed() < Duration::from_secs(8),
            "process boundary timed out"
        );
        rnaa_runtime::test_wait::poll();
    }
}
fn live(pid: i32) -> bool {
    let result = Command::new("ps")
        .args(["-o", "stat=", "-p", &pid.to_string()])
        .output()
        .unwrap();
    result.status.success() && !result.stdout.is_empty() && !result.stdout.starts_with(b"Z")
}
fn start(root: &Path, mode: &str) -> Worker {
    Worker(
        Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "guarded_subprocess_integration::workers::guardian_caller_worker",
                "--nocapture",
            ])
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
fn pids(root: &Path) -> (i32, i32) {
    wait(|| {
        fs::read_to_string(root.join("native.ready"))
            .is_ok_and(|s| s.split_whitespace().count() == 2)
    });
    let s = fs::read_to_string(root.join("native.ready")).unwrap();
    let mut p = s.split_whitespace().map(|p| p.parse().unwrap());
    (p.next().unwrap(), p.next().unwrap())
}
fn released(root: &Path) {
    let pool = ResourcePool::open(&root.join("pool")).unwrap();
    wait(|| pool.snapshot().unwrap().reservations.is_empty());
}
#[test]
fn normal_native_completion_and_failure_have_authenticated_outcomes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources(root.path())?;
    let held = resources.reserve(
        "native",
        ResourceRequest {
            cpu_threads: 3,
            memory_bytes: 96 * 1024 * 1024,
            ..Default::default()
        },
        &|| Ok(()),
    )?;
    let proof = held.child_keepalive()?;
    let mut command = GuardedCommand::new("/bin/sh");
    command.args(["-c", "printf complete; printf diagnostic >&2"]);
    let mut bytes = Vec::new();
    supervise_guarded(
        &command,
        &launcher(),
        &[&proof],
        64 * 1024 * 1024,
        Duration::from_secs(3),
        &|| Ok(()),
        |chunk| {
            bytes.extend_from_slice(chunk);
            Ok(())
        },
    )?;
    assert_eq!(bytes, b"complete");
    command = GuardedCommand::new("/bin/sh");
    command.args(["-c", "printf native-failure >&2; exit 7"]);
    let error = supervise_guarded(
        &command,
        &launcher(),
        &[&proof],
        64 * 1024 * 1024,
        Duration::from_secs(3),
        &|| Ok(()),
        |_| Ok(()),
    )
    .err()
    .context("native failure was accepted")?;
    assert!(error.to_string().contains("native-failure"));
    assert!(error.to_string().contains("Some(7)"));
    let marker = root.path().join("oversized-command-must-not-run");
    command = GuardedCommand::new("/bin/sh");
    command
        .args(["-c", "printf leaked > \"$1\"", "oversized-test"])
        .arg(&marker)
        .arg("X".repeat(65536));
    let error = supervise_guarded(
        &command,
        &launcher(),
        &[&proof],
        64 * 1024 * 1024,
        Duration::from_secs(3),
        &|| Ok(()),
        |_| Ok(()),
    )
    .err()
    .context("oversized command was admitted")?;
    assert!(format!("{error:#}").contains("encoded-byte limit"));
    assert!(!marker.exists());
    drop(proof);
    drop(held);
    released(root.path());
    Ok(())
}
#[test]
fn parent_sigkill_stops_silent_native_work_and_releases_ownership() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "silent");
    let (native, guardian) = pids(root.path());
    assert!(live(native) && live(guardian));
    let pool = ResourcePool::open(&root.path().join("pool")).unwrap();
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
    wait(|| !live(native) && !live(guardian));
    released(root.path());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn killed_parent_keeps_capacity_and_maintenance_pin_until_stopped_guardian_exits() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "silent");
    let (native, guardian) = pids(root.path());
    unsafe {
        assert_eq!(libc::kill(guardian, libc::SIGSTOP), 0);
    }
    let paused = PausedGuardian(guardian);
    wait(|| {
        Command::new("ps")
            .args(["-o", "stat=", "-p", &guardian.to_string()])
            .output()
            .unwrap()
            .stdout
            .starts_with(b"T")
    });
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
    let pool = ResourcePool::open(&root.path().join("pool")).unwrap();
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    let pin = OpenOptions::new()
        .read(true)
        .write(true)
        .open(root.path().join(".rnaa-locks/generation-store.lock"))
        .unwrap();
    assert!(matches!(pin.try_lock(), Err(TryLockError::WouldBlock)));
    drop(paused);
    wait(|| !live(native) && !live(guardian));
    released(root.path());
    wait(|| pin.try_lock().is_ok());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn guardian_sigkill_cannot_leave_an_active_native_process_or_false_success() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "silent");
    let (native, guardian) = pids(root.path());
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
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "stream");
    let (native, guardian) = pids(root.path());
    wait(|| {
        root.path()
            .join("received")
            .metadata()
            .is_ok_and(|m| m.len() > 0)
    });
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
    wait(|| !live(native) && !live(guardian));
    released(root.path());
    fs::write(root.path().join("trigger"), "after shutdown").unwrap();
    rnaa_runtime::test_wait::hold(Duration::from_millis(400));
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
        let error = fs::read_to_string(root.path().join("error")).unwrap();
        assert!(
            error.contains(if mode == "deadline" {
                "deadline"
            } else {
                "RSS"
            }),
            "{error}"
        );
    }
}

#[test]
fn double_supervisor_death_retains_native_capacity_and_cleanup_pin() {
    for mode in ["silent", "closedstdio"] {
        let root = tempfile::tempdir().unwrap();
        let mut worker = start(root.path(), mode);
        let (native, guardian) = pids(root.path());
        unsafe {
            assert_eq!(libc::kill(native, libc::SIGSTOP), 0);
            assert_eq!(libc::kill(worker.0.id() as i32, libc::SIGSTOP), 0);
        }
        let paused = PausedGuardian(native);
        wait(|| {
            Command::new("ps")
                .args(["-o", "stat=", "-p", &native.to_string()])
                .output()
                .unwrap()
                .stdout
                .starts_with(b"T")
        });
        unsafe {
            assert_eq!(libc::kill(guardian, libc::SIGKILL), 0);
        }
        wait(|| !live(guardian));
        worker.0.kill().unwrap();
        worker.0.wait().unwrap();
        let pool = ResourcePool::open(&root.path().join("pool")).unwrap();
        assert_eq!(
            pool.snapshot().unwrap().reservations.len(),
            1,
            "native alone must still own capacity"
        );
        let pin = OpenOptions::new()
            .read(true)
            .write(true)
            .open(root.path().join(".rnaa-locks/generation-store.lock"))
            .unwrap();
        assert!(matches!(pin.try_lock(), Err(TryLockError::WouldBlock)));
        let extra = if mode == "closedstdio" {
            let file = OpenOptions::new()
                .read(true)
                .write(true)
                .open(root.path().join("stdio-owner.lock"))
                .unwrap();
            assert!(
                matches!(file.try_lock(), Err(TryLockError::WouldBlock)),
                "FD-zero ownership was overwritten by child stdio"
            );
            Some(file)
        } else {
            None
        };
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
    use std::sync::atomic::{AtomicBool, Ordering};
    for cancel in [true, false] {
        let root = tempfile::tempdir()?;
        let resources = resources(root.path())?;
        let held = resources.reserve(
            "native",
            ResourceRequest {
                cpu_threads: 3,
                memory_bytes: 96 * 1024 * 1024,
                ..Default::default()
            },
            &|| Ok(()),
        )?;
        let proof = held.child_keepalive()?;
        let cancelled = AtomicBool::new(false);
        let mut first = true;
        let mut command = GuardedCommand::new("/bin/sh");
        command.args([
            "-c",
            "while :; do printf streaming; printf diagnostic >&2; done",
        ]);
        let result = supervise_guarded(
            &command,
            &launcher(),
            &[&proof],
            64 * 1024 * 1024,
            Duration::from_millis(150),
            &|| {
                if cancelled.load(Ordering::SeqCst) {
                    bail!("cancelled guarded output");
                }
                Ok(())
            },
            |_| {
                if first {
                    first = false;
                    if cancel {
                        cancelled.store(true, Ordering::SeqCst);
                    } else {
                        rnaa_runtime::test_wait::hold(Duration::from_millis(300));
                    }
                }
                Ok(())
            },
        );
        let error = result
            .err()
            .context("guarded output unexpectedly succeeded")?;
        assert!(
            error.to_string().contains(if cancel {
                "cancelled guarded output"
            } else {
                "deadline"
            }),
            "{error:#}"
        );
        drop(proof);
        drop(held);
        released(root.path());
    }
    Ok(())
}

#[test]
fn parent_death_before_guardian_dispatch_never_starts_native_work() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "handoff");
    wait(|| {
        root.path()
            .join("guardian.starting")
            .metadata()
            .is_ok_and(|m| m.len() > 0)
    });
    let guardian = fs::read_to_string(root.path().join("guardian.starting"))
        .unwrap()
        .parse()
        .unwrap();
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
    let pool = ResourcePool::open(&root.path().join("pool")).unwrap();
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    fs::write(root.path().join("release.guardian"), "continue").unwrap();
    wait(|| !live(guardian));
    released(root.path());
    assert!(!root.path().join("native.ready").exists());
    assert!(!root.path().join("accepted").exists());
}
#[test]
fn concurrent_fork_cannot_hide_parent_death_by_holding_a_lifeline_copy() {
    let root = tempfile::tempdir().unwrap();
    let mut worker = start(root.path(), "forkcopy");
    let (native, guardian) = pids(root.path());
    wait(|| {
        root.path()
            .join("foreign.ready")
            .metadata()
            .is_ok_and(|m| m.len() == 4)
    });
    let bytes = fs::read(root.path().join("foreign.ready")).unwrap();
    let foreign = i32::from_ne_bytes(bytes.try_into().unwrap());
    worker.0.kill().unwrap();
    worker.0.wait().unwrap();
    let start = Instant::now();
    wait(|| !live(native) && !live(guardian));
    assert!(
        start.elapsed() < Duration::from_secs(2),
        "guardian waited for a leaked lifeline instead of checking its kernel parent"
    );
    assert!(
        live(foreign),
        "the concurrent pre-exec fork must still hold its inherited descriptors"
    );
    let pool = ResourcePool::open(&root.path().join("pool")).unwrap();
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    wait(|| !live(foreign));
    released(root.path());
    assert!(!root.path().join("accepted").exists());
}

#[test]
fn short_tool_exit_does_not_turn_a_transient_rss_race_into_failure() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = resources(root.path())?;
    let held = resources.reserve(
        "short-tools",
        ResourceRequest {
            cpu_threads: 3,
            memory_bytes: 96 * 1024 * 1024,
            ..Default::default()
        },
        &|| Ok(()),
    )?;
    let proof = held.child_keepalive()?;
    for _ in 0..32 {
        let mut command = GuardedCommand::new("/bin/sh");
        command.args(["-c", "printf complete"]);
        let mut bytes = Vec::new();
        supervise_guarded(
            &command,
            &launcher(),
            &[&proof],
            64 * 1024 * 1024,
            Duration::from_secs(3),
            &|| Ok(()),
            |chunk| {
                bytes.extend_from_slice(chunk);
                Ok(())
            },
        )?;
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
