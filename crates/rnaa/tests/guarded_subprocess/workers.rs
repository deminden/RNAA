use super::*;
use std::io::Write;
#[test]
pub(super) fn guardian_caller_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_GUARDIAN_TEST_ROOT") else {
        return Ok(());
    };
    let root = std::path::PathBuf::from(root);
    let mode = std::env::var("RNAA_GUARDIAN_TEST_MODE")?;
    let init = Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(&root)
        .arg("init")
        .output()?;
    assert!(init.status.success());
    let db = rnaa_core::Database::open(&root)?;
    let pin = GenerationStorePin::acquire(db.path(), "guardian test")?;
    let resources = resources(&root)?;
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
    let pin_proof = pin.child_keepalive()?;
    let mut command = GuardedCommand::new("/bin/sh");
    let script = if mode == "closed_complete" {
        "printf complete"
    } else if mode == "forkcopy" {
        "printf '%s %s' \"$$\" \"$PPID\" > \"$1/native.ready\"; printf started; while :; do :; done"
    } else if mode == "stream" {
        "printf '%s %s' \"$$\" \"$PPID\" > \"$1/native.ready\"; (while [ ! -f \"$1/trigger\" ]; do sleep 0.01; done; sleep 0.25; printf leaked > \"$1/late\") & while :; do printf streaming; done"
    } else {
        "printf '%s %s' \"$$\" \"$PPID\" > \"$1/native.ready\"; while :; do :; done"
    };
    command.args(["-c", script, "guardian-test"]).arg(&root);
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
            &|| Ok(()),
            |chunk| {
                if mode == "forkcopy" && !foreign_started {
                    foreign_started = true;
                    fork_with_inherited_lifeline(&root)?;
                }
                received.write_all(chunk)?;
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
            fs::write(root.join("error"), format!("{error:#}"))?;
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
    fs::write(
        root.join("guardian.starting"),
        std::process::id().to_string(),
    )?;
    let start = Instant::now();
    while !root.join("release.guardian").exists() {
        if start.elapsed() > Duration::from_secs(5) {
            bail!("startup test barrier expired");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    if let Some(result) = rnaa_core::subprocess::dispatch_guardian() {
        return result;
    }
    bail!("helper did not dispatch")
}
fn fork_with_inherited_lifeline(root: &Path) -> Result<()> {
    use std::os::{fd::AsRawFd, unix::process::CommandExt};
    let ready = File::create(root.join("foreign.ready"))?;
    std::thread::spawn(move || -> Result<()> {
        let fd = ready.as_raw_fd();
        let mut command = Command::new("/bin/sleep");
        command.arg("0").stdout(Stdio::null()).stderr(Stdio::null());
        // SAFETY: this isolated test pauses a concurrent fork using only raw
        // async-signal-safe syscalls. No allocator or Rust lock runs after fork.
        unsafe {
            command.pre_exec(move || {
                let pid = libc::getpid().to_ne_bytes();
                if libc::write(fd, pid.as_ptr().cast(), pid.len()) != pid.len() as isize {
                    return Err(std::io::Error::last_os_error());
                }
                let mut remaining = libc::timespec {
                    tv_sec: 4,
                    tv_nsec: 0,
                };
                while libc::nanosleep(&remaining, &mut remaining) < 0 {
                    if std::io::Error::last_os_error().kind() != std::io::ErrorKind::Interrupted {
                        return Err(std::io::Error::last_os_error());
                    }
                }
                Ok(())
            });
        }
        let mut child = command.spawn()?;
        drop(ready);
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
