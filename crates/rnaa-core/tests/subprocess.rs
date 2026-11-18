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
fn automatic_or_foreign_child_reaping_is_refused_before_spawn() -> Result<()> {
    for policy in ["ignore", "no-cld-wait", "handler"] {
        let result = Command::new(std::env::current_exe()?)
            .args([
                "--exact",
                "subprocess::child_ownership_policy_worker",
                "--nocapture",
            ])
            .env("RNAA_CHILD_POLICY_TEST", policy)
            .output()?;
        assert!(
            result.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&result.stdout),
            String::from_utf8_lossy(&result.stderr)
        );
    }
    Ok(())
}

#[test]
fn child_ownership_policy_worker() -> Result<()> {
    let Some(policy) = std::env::var_os("RNAA_CHILD_POLICY_TEST") else {
        return Ok(());
    };
    extern "C" fn handler(_: libc::c_int) {}
    let mut action = unsafe { std::mem::zeroed::<libc::sigaction>() };
    action.sa_sigaction = match policy.to_str().unwrap() {
        "ignore" => libc::SIG_IGN,
        "no-cld-wait" => {
            action.sa_flags = libc::SA_NOCLDWAIT;
            libc::SIG_DFL
        }
        "handler" => handler as *const () as usize,
        _ => unreachable!(),
    };
    // Isolated process: no other test or normal child owner can observe this.
    unsafe {
        libc::sigemptyset(&mut action.sa_mask);
    }
    assert_eq!(
        unsafe { libc::sigaction(libc::SIGCHLD, &action, std::ptr::null_mut()) },
        0
    );
    let root = tempfile::tempdir()?;
    let marker = root.path().join("must-not-spawn");
    let mut command = Command::new("/bin/sh");
    command
        .args(["-c", "printf spawned > \"$1\"", "child-policy"])
        .arg(&marker);
    let error = supervise(&mut command, 64 * 1024 * 1024, &|| Ok(()), |_| Ok(())).unwrap_err();
    assert!(
        error.to_string().contains("default SIGCHLD ownership"),
        "{error:#}"
    );
    use rnaa_core::subprocess::{GuardedCommand, GuardianLaunch, supervise_guarded};
    let proof = std::fs::File::create(root.path().join("owner"))?;
    proof.lock()?;
    let mut command = GuardedCommand::new("/bin/sh");
    command
        .args(["-c", "printf spawned > \"$1\"", "child-policy"])
        .arg(&marker);
    let error = supervise_guarded(
        &command,
        &GuardianLaunch::current()?,
        &[&proof],
        64 * 1024 * 1024,
        Duration::from_secs(1),
        &|| Ok(()),
        |_| Ok(()),
    )
    .unwrap_err();
    assert!(
        error.to_string().contains("default SIGCHLD ownership"),
        "{error:#}"
    );
    assert!(!marker.exists());
    Ok(())
}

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
            "(sleep 30; printf leaked > \"$1\") & printf started; exit 0",
            "supervisor-test",
        ])
        .arg(&marker);
    let start = Instant::now();
    let mut output = Vec::new();
    // Completion requires EOF on both inherited pipes. A writer that stays alive
    // for 30 seconds cannot satisfy this check by exiting naturally; supervision
    // must stop it. Allow process startup without a subsecond scheduling race.
    supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if start.elapsed() > Duration::from_secs(3) {
                bail!("deadline");
            }
            Ok(())
        },
        |chunk| {
            output.extend_from_slice(chunk);
            Ok(())
        },
    )?;
    assert_eq!(output, b"started");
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
#[path = "subprocess/late_join.rs"]
mod late_join;
