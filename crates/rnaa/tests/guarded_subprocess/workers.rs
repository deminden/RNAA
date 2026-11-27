use super::*;
#[test]
pub(super) fn guardian_caller_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_GUARDIAN_TEST_ROOT") else {
        return Ok(());
    };
    let root = std::path::PathBuf::from(root);
    let mode = std::env::var("RNAA_GUARDIAN_TEST_MODE")?;
    let init = crate::support::commands::root_command(&root)
        .arg("init")
        .output()?;
    assert!(init.status.success());
    let db = rnaa_storage::Database::open(&root)?;
    let pin = GenerationStorePin::acquire(db.path(), &rnaa_storage::Fence::never())?;
    let resources = resources(&root)?;
    let held = reserve_native(&resources, "native")?;
    let proof = held.child_keepalive()?;
    let pin_proof = pin.child_keepalive()?;
    let mut command = GuardedCommand::new("/bin/sh");
    let script = if mode == "closed_complete" {
        "printf complete"
    } else if mode == "stream" {
        r#"
            mkfifo "$1/trigger" || exit 1
            (IFS= read -r trigger < "$1/trigger" && printf leaked > "$1/late") &
            printf '%s %s %s\n' "$$" "$PPID" "$!"
            while :; do printf streaming; done
        "#
    } else {
        r#"
            mkfifo "$1/native.block" || exit 1
            case "$2" in
                silent|closedstdio|forkcopy) printf '%s %s\n' "$$" "$PPID" ;;
                handoff) printf started > "$1/native.ready" ;;
            esac
            IFS= read -r release < "$1/native.block"
        "#
    };
    command
        .args(["-c", script, "guardian-test"])
        .arg(&root)
        .arg(&mode);
    let mut received = File::create(root.join("received"))?;
    let mut launch = launcher();
    if mode == "handoff" {
        launch.executable = std::env::current_exe()?;
        launch.arguments = vec![
            "--exact".into(),
            "guarded_subprocess_integration::workers::guardian_delayed_startup_worker".into(),
            "--nocapture".into(),
        ];
    }
    let mut ready = match mode.as_str() {
        "silent" | "closedstdio" | "forkcopy" | "stream" => {
            Some(UnixStream::connect(root.join("native.sock"))?)
        }
        _ => None,
    };
    let mut foreign_started = false;
    let result = {
        let _stdio = if mode.starts_with("closed") {
            Some(ClosedStdio::new()?)
        } else {
            None
        };
        let extra = if mode.starts_with("closed") {
            use std::os::fd::AsRawFd;
            let file = OpenOptions::new()
                .read(true)
                .write(true)
                .create(true)
                .truncate(false)
                .open(root.join("stdio-owner.lock"))?;
            assert_eq!(file.as_raw_fd(), 0);
            file.try_lock()?;
            Some(file)
        } else {
            None
        };
        let mut keepalive = vec![&proof, &pin_proof];
        if let Some(file) = &extra {
            keepalive.push(file);
        }
        supervise_guarded(
            &command,
            &launch,
            &keepalive,
            if mode == "memory" {
                1
            } else {
                64 * 1024 * 1024
            },
            if mode == "deadline" {
                Duration::from_millis(200)
            } else {
                Duration::from_secs(10)
            },
            &rnaa_storage::Fence::never(),
            |chunk| {
                received.write_all(chunk)?;
                // Native stdout may split the readiness line across chunks.
                if let Some(socket) = &mut ready {
                    if let Some(end) = chunk.iter().position(|&byte| byte == b'\n') {
                        socket.write_all(&chunk[..=end])?;
                        ready = None;
                    } else {
                        socket.write_all(chunk)?;
                    }
                }
                if mode == "forkcopy" && !foreign_started {
                    foreign_started = true;
                    fork_with_inherited_lifeline(&root)?;
                }
                Ok(())
            },
        )
    };
    match result {
        Ok(_) => {
            fs::write(root.join("accepted"), "success")?;
            if mode != "closed_complete" {
                bail!("silent worker unexpectedly completed");
            }
        }
        Err(error) => {
            fs::write(
                root.join("error"),
                serde_json::to_vec(&(condition(&error), format!("{error:#}")))?,
            )?;
        }
    }
    Ok(())
}

#[test]
fn guardian_delayed_startup_worker() -> Result<()> {
    if std::env::var("RNAA_GUARDIAN_TEST_MODE").ok().as_deref() != Some("handoff") {
        return Ok(());
    }
    let root = std::path::PathBuf::from(std::env::var_os("RNAA_GUARDIAN_TEST_ROOT").unwrap());
    let mut handoff = UnixStream::connect(root.join("guardian.sock"))?;
    handoff.set_read_timeout(Some(WORKER_WAIT))?;
    handoff.write_all(&std::process::id().to_ne_bytes())?;
    handoff
        .read_exact(&mut [0])
        .context("startup test barrier did not release")?;
    drop(handoff);
    if let Some(result) = rnaa_storage::subprocess::dispatch_guardian() {
        return result;
    }
    bail!("helper did not dispatch")
}
fn fork_with_inherited_lifeline(root: &Path) -> Result<()> {
    use std::os::{fd::AsRawFd, unix::process::CommandExt};
    let release = UnixStream::connect(root.join("release-foreign.sock"))?;
    std::thread::spawn(move || -> Result<()> {
        let release_fd = release.as_raw_fd();
        let mut command = Command::new("/usr/bin/true");
        command.stdout(Stdio::null()).stderr(Stdio::null());
        // SAFETY: this isolated test pauses a concurrent fork using only raw
        // async-signal-safe syscalls. No allocator or Rust lock runs after fork.
        unsafe {
            command.pre_exec(move || {
                let pid = libc::getpid().to_ne_bytes();
                if libc::write(release_fd, pid.as_ptr().cast(), pid.len()) != pid.len() as isize {
                    return Err(std::io::Error::last_os_error());
                }
                let mut byte = 0_u8;
                while libc::read(release_fd, (&mut byte as *mut u8).cast(), 1) < 0 {
                    if std::io::Error::last_os_error().kind() != std::io::ErrorKind::Interrupted {
                        return Err(std::io::Error::last_os_error());
                    }
                }
                Ok(())
            });
        }
        let mut child = command.spawn()?;
        drop(release);
        child.wait()?;
        Ok(())
    });
    Ok(())
}

// This isolated worker deliberately closes stdio and supplies a real lock at FD
// zero. Restore the original handles before the harness prints its test result.
struct ClosedStdio {
    input: File,
    output: File,
}
impl ClosedStdio {
    fn new() -> Result<Self> {
        use std::os::fd::FromRawFd;
        let duplicate = |fd| -> Result<File> {
            let copy = unsafe { libc::fcntl(fd, libc::F_DUPFD_CLOEXEC, 3) };
            if copy < 0 {
                return Err(std::io::Error::last_os_error().into());
            }
            Ok(unsafe { File::from_raw_fd(copy) })
        };
        let input = duplicate(0)?;
        let output = duplicate(1)?;
        unsafe {
            libc::close(0);
            libc::close(1);
        }
        Ok(Self { input, output })
    }
}
impl Drop for ClosedStdio {
    fn drop(&mut self) {
        use std::os::fd::AsRawFd;
        unsafe {
            libc::dup2(self.input.as_raw_fd(), 0);
            libc::dup2(self.output.as_raw_fd(), 1);
        }
    }
}
