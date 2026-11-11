//! A child can retain an inherited pin briefly before close-on-exec runs.
use super::*;
use std::{
    io::{Read, Write},
    os::{
        fd::AsRawFd,
        unix::{net::UnixStream, process::CommandExt},
    },
    process::{Command, Stdio},
    time::Duration,
};

#[test]
fn inherited_pin_during_spawn_handoff_keeps_cleanup_busy_after_parent_drop() -> Result<()> {
    // Isolate the deliberate pre-exec pause from other parallel tests' handles.
    let output = Command::new(std::env::current_exe()?)
        .args([
            "--exact",
            "generations::gc::unpublished::tests::handoff::handoff_worker",
            "--nocapture",
        ])
        .env("RNAA_PIN_HANDOFF_TEST_WORKER", "1")
        .output()?;
    assert!(
        output.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

#[test]
fn handoff_worker() -> Result<()> {
    if std::env::var_os("RNAA_PIN_HANDOFF_TEST_WORKER").is_none() {
        return Ok(());
    }
    let (_root, db) = setup()?;
    let head = abandoned(&db, false)?;
    let pin = crate::generations::GenerationStorePin::acquire(db.path(), "spawn handoff")?;
    let (mut ready, child_ready) = UnixStream::pair()?;
    let (mut release, child_release) = UnixStream::pair()?;
    ready.set_read_timeout(Some(Duration::from_secs(5)))?;
    let parent_ready_fd = ready.as_raw_fd();
    let parent_release_fd = release.as_raw_fd();
    let child_ready_fd = child_ready.as_raw_fd();
    let child_release_fd = child_release.as_raw_fd();
    let executable = std::env::current_exe()?;
    let spawn = std::thread::spawn(move || -> std::io::Result<std::process::ExitStatus> {
        // Keep these parent handles alive until spawn completes its handshake.
        let _streams = (child_ready, child_release);
        let mut command = Command::new(executable);
        command.args(["--exact", "__rnaa_pin_handoff_exec_no_tests__"]);
        command
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null());
        // SAFETY: pre_exec uses only async-signal-safe descriptor operations.
        // Close the child's parent-end copies so any parent unwind unblocks the
        // read via EOF. No allocator or Rust lock is used after fork.
        unsafe {
            command.pre_exec(move || {
                libc::close(parent_ready_fd);
                libc::close(parent_release_fd);
                let byte = [1_u8];
                if libc::write(child_ready_fd, byte.as_ptr().cast(), 1) != 1 {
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
    // The parent's pin is gone, but a concurrent fork still owns its open-file
    // description until exec closes the inherited descriptor.
    let report = db.unpublished_generation_gc(options(true))?;
    assert!(report.busy);
    assert!(report.entries.is_empty());
    assert!(Receipt::all(&db)?.is_empty());
    assert!(head.payload_path.exists());
    release.write_all(&[1])?;
    assert!(spawn.join().expect("spawn worker panicked")?.success());
    let report = collect_when_idle(&db, options(true))?;
    assert_eq!(entry(&report, &head).state, "TRASHED");
    Ok(())
}
