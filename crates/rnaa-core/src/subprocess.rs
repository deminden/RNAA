//! Bounded nonblocking supervision; error/cancellation kills and joins the child.
use anyhow::{Context, Result, bail};
use std::{
    io::{ErrorKind, Read},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

const CAPTURE: usize = 64 * 1024;
#[derive(Debug, serde::Serialize)]
pub struct ProcessStats {
    pub peak_observed_rss: u64,
}

#[cfg(unix)]
struct OwnedChild {
    child: Child,
    group: i32,
    finished: bool,
}
#[cfg(unix)]
impl Drop for OwnedChild {
    fn drop(&mut self) {
        // The tool's native threads are part of this process. A separate process
        // group also prevents inherited pipe writers surviving failed attempts.
        if !self.finished {
            unsafe {
                libc::kill(-self.group, libc::SIGKILL);
            }
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
    }
}
#[cfg(unix)]
fn exited(child: &Child) -> Result<bool> {
    // WNOWAIT keeps the PID reserved until group shutdown and wait, preventing
    // a late kill from targeting a reused process/group identifier.
    let mut info = unsafe { std::mem::zeroed::<libc::siginfo_t>() };
    let result = unsafe {
        libc::waitid(
            libc::P_PID,
            child.id() as libc::id_t,
            &mut info,
            libc::WEXITED | libc::WNOHANG | libc::WNOWAIT,
        )
    };
    if result < 0 {
        return Err(std::io::Error::last_os_error()).context("cannot inspect extractor exit");
    }
    #[cfg(target_os = "macos")]
    let pid = info.si_pid;
    #[cfg(not(target_os = "macos"))]
    let pid = unsafe { info.si_pid() };
    Ok(pid != 0)
}
#[cfg(unix)]
fn nonblocking(fd: std::os::fd::RawFd) -> Result<()> {
    let flags = unsafe { libc::fcntl(fd, libc::F_GETFL) };
    if flags < 0 || unsafe { libc::fcntl(fd, libc::F_SETFL, flags | libc::O_NONBLOCK) } < 0 {
        return Err(std::io::Error::last_os_error()).context("cannot supervise extractor pipe");
    }
    Ok(())
}
#[cfg(target_os = "linux")]
fn rss(pid: u32) -> Result<u64> {
    let path = format!("/proc/{pid}/statm");
    let mut data = String::new();
    std::fs::File::open(path)?
        .take(1024)
        .read_to_string(&mut data)?;
    let pages: u64 = data
        .split_whitespace()
        .nth(1)
        .context("missing extractor RSS")?
        .parse()?;
    let size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    if size <= 0 {
        bail!("cannot determine extractor RSS page size");
    }
    pages
        .checked_mul(size as u64)
        .context("extractor RSS overflows")
}
#[cfg(target_os = "macos")]
fn rss(pid: u32) -> Result<u64> {
    let mut info = std::mem::MaybeUninit::<libc::proc_taskinfo>::uninit();
    let size = std::mem::size_of::<libc::proc_taskinfo>();
    let read = unsafe {
        libc::proc_pidinfo(
            pid as i32,
            libc::PROC_PIDTASKINFO,
            0,
            info.as_mut_ptr().cast(),
            size as i32,
        )
    };
    if read != size as i32 {
        return Err(std::io::Error::last_os_error()).context("cannot observe extractor RSS");
    }
    Ok(unsafe { info.assume_init() }.pti_resident_size)
}
#[cfg(all(unix, not(any(target_os = "linux", target_os = "macos"))))]
fn rss(_pid: u32) -> Result<u64> {
    bail!("extractor supervision is qualified only on Linux and macOS");
}

#[cfg(unix)]
pub fn supervise(
    command: &mut Command,
    memory: u64,
    check: &dyn Fn() -> Result<()>,
    mut consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    use std::os::{fd::AsRawFd, unix::process::CommandExt};
    check()?;
    let child = command
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .process_group(0)
        .spawn()
        .context("cannot start external tool")?;
    let group = i32::try_from(child.id()).context("invalid extractor process ID")?;
    let mut owned = OwnedChild {
        child,
        group,
        finished: false,
    };
    let mut out = owned
        .child
        .stdout
        .take()
        .context("extractor stdout missing")?;
    let mut err = owned
        .child
        .stderr
        .take()
        .context("extractor stderr missing")?;
    nonblocking(out.as_raw_fd())?;
    nonblocking(err.as_raw_fd())?;
    let mut buffer = [0_u8; CAPTURE];
    let mut diagnostic = Vec::new();
    let (mut out_eof, mut err_eof) = (false, false);
    let mut done = false;
    let mut next_memory = Instant::now();
    let mut stats = ProcessStats {
        peak_observed_rss: 0,
    };
    loop {
        check()?;
        if !done {
            done = exited(&owned.child)?;
        }
        if !done && Instant::now() >= next_memory {
            // An exiting child can disappear from platform task inspection. It
            // is accepted only after waitid proves that this child has exited.
            let observed = match rss(owned.child.id()) {
                Ok(bytes) => bytes,
                Err(error) => {
                    done = exited(&owned.child)?;
                    if !done {
                        return Err(error);
                    }
                    0
                }
            };
            stats.peak_observed_rss = stats.peak_observed_rss.max(observed);
            if observed > memory {
                bail!("external tool observed RSS {observed} exceeds its {memory}-byte allowance");
            }
            next_memory = Instant::now() + Duration::from_millis(20);
        }
        let mut progressed = false;
        if !out_eof {
            match out.read(&mut buffer) {
                Ok(0) => out_eof = true,
                Ok(n) => {
                    consume(&buffer[..n])?;
                    progressed = true;
                }
                Err(error) if error.kind() == ErrorKind::WouldBlock => {}
                Err(error) if error.kind() == ErrorKind::Interrupted => continue,
                Err(error) => return Err(error).context("extractor stdout failed"),
            }
        }
        if !err_eof {
            match err.read(&mut buffer) {
                Ok(0) => err_eof = true,
                Ok(n) => {
                    diagnostic.extend_from_slice(&buffer[..n.min(CAPTURE - diagnostic.len())]);
                    progressed = true;
                }
                Err(error) if error.kind() == ErrorKind::WouldBlock => {}
                Err(error) if error.kind() == ErrorKind::Interrupted => continue,
                Err(error) => return Err(error).context("extractor stderr failed"),
            }
        }
        if out_eof && err_eof && done {
            unsafe {
                libc::kill(-owned.group, libc::SIGKILL);
            }
            let status = owned.child.wait()?;
            owned.finished = true;
            if !status.success() {
                bail!(
                    "external tool failed ({status}): {}",
                    String::from_utf8_lossy(&diagnostic)
                );
            }
            check()?;
            return Ok(stats);
        }
        if !progressed {
            std::thread::sleep(Duration::from_millis(5));
        }
    }
}
#[cfg(not(unix))]
pub fn supervise(
    _command: &mut Command,
    _memory: u64,
    _check: &dyn Fn() -> Result<()>,
    _consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    bail!("xsra extraction is qualified only on Linux and macOS");
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicBool, Ordering};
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
        assert!(
            supervise(
                &mut command,
                64 * 1024 * 1024,
                &|| {
                    if start.elapsed() > Duration::from_millis(150) {
                        bail!("deadline");
                    }
                    Ok(())
                },
                |_| Ok(())
            )
            .is_err()
        );
        std::thread::sleep(Duration::from_millis(600));
        assert!(
            !marker.exists(),
            "descendant continued writing after supervisor returned"
        );
        Ok(())
    }
}

#[cfg(all(test, unix))]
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
