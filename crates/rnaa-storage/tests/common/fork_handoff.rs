//! Reproduce the interval when a child holds an inherited lock before exec.
use anyhow::Result;
use std::{
    io::{Read, Write},
    os::{
        fd::AsRawFd,
        unix::{net::UnixStream, process::CommandExt},
    },
    process::{Command, Stdio},
    time::Duration,
};

pub(super) fn run_isolated(worker: &str, flag: &str) -> Result<()> {
    let output = Command::new(std::env::current_exe()?)
        .args(["--exact", worker, "--nocapture"])
        .env(flag, "1")
        .output()?;
    assert!(
        output.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

pub(super) fn while_child_holds_pin<T>(pin: T, check: impl FnOnce() -> Result<()>) -> Result<()> {
    let (ready, child_ready) = UnixStream::pair()?;
    let (release, child_release) = UnixStream::pair()?;
    ready.set_read_timeout(Some(Duration::from_secs(5)))?;
    let parent_ready_fd = ready.as_raw_fd();
    let parent_release_fd = release.as_raw_fd();
    let child_ready_fd = child_ready.as_raw_fd();
    let child_release_fd = child_release.as_raw_fd();
    let executable = std::env::current_exe()?;
    std::thread::scope(move |scope| {
        let (mut ready, mut release) = (ready, release);
        let spawn = scope.spawn(move || -> std::io::Result<std::process::ExitStatus> {
            let _streams = (child_ready, child_release);
            let mut command = Command::new(executable);
            command
                .args(["--exact", "__rnaa_handoff_exec_no_tests__"])
                .stdin(Stdio::null())
                .stdout(Stdio::null())
                .stderr(Stdio::null());
            // SAFETY: pre_exec uses async-signal-safe descriptor operations.
            // Close parent-end copies so a failed test releases the child via EOF.
            unsafe {
                command.pre_exec(move || {
                    libc::close(parent_ready_fd);
                    libc::close(parent_release_fd);
                    if libc::write(child_ready_fd, [1_u8].as_ptr().cast(), 1) != 1 {
                        return Err(std::io::Error::last_os_error());
                    }
                    let mut byte = [0_u8];
                    if libc::read(child_release_fd, byte.as_mut_ptr().cast(), 1) != 1 {
                        return Err(std::io::Error::last_os_error());
                    }
                    Ok(())
                });
            }
            command.spawn()?.wait()
        });
        ready.read_exact(&mut [0_u8])?;
        drop(pin);
        let observed = check();
        release.write_all(&[1])?;
        assert!(spawn.join().expect("spawn worker panicked")?.success());
        observed
    })
}
