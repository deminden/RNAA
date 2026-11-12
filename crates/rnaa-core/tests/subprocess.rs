//! OS process/fork tests run separately from core catalog/pin unit tests.
#![cfg(unix)]
use anyhow::{Context, Result, bail};
use rnaa_core::subprocess::supervise;
use std::{
    process::Command,
    sync::atomic::{AtomicBool, Ordering},
    time::{Duration, Instant},
};

#[test]
fn cancellation_after_output_stops_and_joins_the_child() -> Result<()> {
    let cancelled = AtomicBool::new(false);
    let mut command = Command::new("/bin/sh");
    command.args(["-c", "printf started; exec sleep 30"]);
    let start = Instant::now();
    let error = supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if cancelled.load(Ordering::SeqCst) {
                bail!("cancelled after output");
            }
            Ok(())
        },
        |_| {
            cancelled.store(true, Ordering::SeqCst);
            Ok(())
        },
    )
    .err()
    .context("child ignored cancellation")?;
    assert!(error.to_string().contains("cancelled after output"));
    assert!(start.elapsed() < Duration::from_secs(3));
    Ok(())
}
#[test]
fn stderr_flood_and_stalled_output_remain_cancellable() -> Result<()> {
    let mut command = Command::new("/bin/sh");
    command.args([
        "-c",
        "while :; do printf 'diagnostic diagnostic diagnostic\\n' >&2; done",
    ]);
    let start = Instant::now();
    let error = supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if start.elapsed() > Duration::from_millis(200) {
                bail!("deadline");
            }
            Ok(())
        },
        |_| Ok(()),
    )
    .err()
    .context("flooding child outlived deadline")?;
    assert!(error.to_string().contains("deadline"));
    assert!(start.elapsed() < Duration::from_secs(3));
    Ok(())
}
#[test]
fn exited_parent_does_not_leave_inherited_pipe_writers_running() -> Result<()> {
    let root = tempfile::tempdir()?;
    let marker = root.path().join("must-not-exist");
    let mut command = Command::new("/bin/sh");
    command
        .args([
            "-c",
            "(sleep 0.5; printf leaked > \"$1\") & printf started; exit 0",
            "supervisor-test",
        ])
        .arg(&marker);
    let start = Instant::now();
    supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if start.elapsed() > Duration::from_millis(150) {
                bail!("deadline");
            }
            Ok(())
        },
        |_| Ok(()),
    )?;
    std::thread::sleep(Duration::from_millis(600));
    assert!(
        !marker.exists(),
        "descendant continued writing after supervisor returned"
    );
    Ok(())
}

#[test]
fn observed_child_memory_excess_stops_the_process() -> Result<()> {
    let mut command = Command::new("/bin/sh");
    command.args(["-c", "exec sleep 30"]);
    let start = Instant::now();
    let error = supervise(&mut command, 1, &|| Ok(()), |_| Ok(()))
        .err()
        .context("RSS excess was ignored")?;
    assert!(error.to_string().contains("RSS"));
    assert!(start.elapsed() < Duration::from_secs(3));
    Ok(())
}

#[test]
fn stopped_child_is_not_an_exited_child() -> Result<()> {
    use std::sync::atomic::AtomicU32;
    let stopped = AtomicU32::new(0);
    let started = std::cell::Cell::new(None);
    let mut command = Command::new("/bin/sh");
    command.args(["-c", "printf '%s\\n' \"$$\"; exec sleep 30"]);
    let mut bytes = Vec::new();
    let result = supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if stopped.load(Ordering::SeqCst) != 0 {
                let start = started.get().unwrap_or_else(Instant::now);
                started.set(Some(start));
                if start.elapsed() > Duration::from_millis(150) {
                    bail!("cancelled stopped child");
                }
            }
            Ok(())
        },
        |chunk| {
            bytes.extend_from_slice(chunk);
            if stopped.load(Ordering::SeqCst) == 0 && bytes.ends_with(b"\n") {
                let pid: u32 = std::str::from_utf8(&bytes)?.trim().parse()?;
                // The supervisor owns this unreaped, long-lived child PID.
                unsafe {
                    assert_eq!(libc::kill(pid as i32, libc::SIGSTOP), 0);
                }
                stopped.store(pid, Ordering::SeqCst);
            }
            Ok(())
        },
    );
    let error = result
        .err()
        .context("stopped child was accepted as exited")?;
    assert!(
        error.to_string().contains("cancelled stopped child"),
        "{error:#}"
    );
    Ok(())
}
#[path = "subprocess/handoff.rs"]
mod handoff;
