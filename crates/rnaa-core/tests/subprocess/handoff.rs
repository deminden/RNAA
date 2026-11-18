//! Reproduce the inherited-lock interval without sharing any other test's FDs.
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig,
    shared_store::SharedStore,
    util::{compute_sha256, file_size},
};
use std::{
    fs,
    io::{Read, Write},
    os::{
        fd::AsRawFd,
        unix::{net::UnixStream, process::CommandExt},
    },
    process::{Command, Stdio},
    time::Duration,
};

#[test]
fn inherited_blob_pin_is_busy_after_parent_drop_until_the_child_execs() -> Result<()> {
    let result = Command::new(std::env::current_exe()?)
        .args([
            "--exact",
            "subprocess::handoff::isolated_blob_handoff_worker",
            "--nocapture",
        ])
        .env("RNAA_BLOB_FORK_HANDOFF_WORKER", "1")
        .output()?;
    assert!(
        result.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    Ok(())
}
#[test]
fn isolated_blob_handoff_worker() -> Result<()> {
    if std::env::var_os("RNAA_BLOB_FORK_HANDOFF_WORKER").is_none() {
        return Ok(());
    }
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let project = root.path().join("project");
    fs::create_dir(&project)?;
    let db = Database::create(&project, &ProjectConfig::default())?;
    let path = root.path().join("payload");
    fs::write(&path, b"immutable blob")?;
    let hash = compute_sha256(&path)?;
    let publication = store.prepare(&db, &path, &hash, file_size(&path)?)?;
    let payload = publication.record().storage_path.clone();
    drop(publication);
    let pin = store.pin(&hash, "fork handoff")?;
    let (mut ready, child_ready) = UnixStream::pair()?;
    let (mut release, child_release) = UnixStream::pair()?;
    ready.set_read_timeout(Some(Duration::from_secs(5)))?;
    let parent_ready = ready.as_raw_fd();
    let parent_release = release.as_raw_fd();
    let child_ready_fd = child_ready.as_raw_fd();
    let child_release_fd = child_release.as_raw_fd();
    let executable = std::env::current_exe()?;
    let spawn = std::thread::spawn(move || -> std::io::Result<std::process::ExitStatus> {
        let _streams = (child_ready, child_release);
        let mut command = Command::new(executable);
        command
            .args(["--exact", "__rnaa_blob_handoff_exec_no_tests__"])
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null());
        // SAFETY: only async-signal-safe descriptor syscalls run after fork.
        // Close the child's parent-end copies so parent unwind releases EOF.
        unsafe {
            command.pre_exec(move || {
                libc::close(parent_ready);
                libc::close(parent_release);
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
    let error = store
        .restore(&hash)
        .err()
        .context("inherited blob lock was reclaimed before exec")?;
    assert!(
        error.to_string().contains("shared blob is busy"),
        "{error:#}"
    );
    release.write_all(&[1])?;
    assert!(spawn.join().expect("spawn worker panicked")?.success());
    store.restore(&hash)?;
    assert_eq!(fs::read(payload)?, b"immutable blob");
    Ok(())
}
