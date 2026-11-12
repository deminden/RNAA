//! Bounded nonblocking supervision; error/cancellation kills and joins the child.
use anyhow::{Context, Result, bail};
use std::{
    io::{ErrorKind, Read},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

const CAPTURE: usize = 64 * 1024;
/// PID reservation requires exclusive child reaping. Embedders must also refrain
/// from waitpid(-1) or changing SIGCHLD while a supervised child is alive.
#[cfg(unix)]
fn require_child_ownership() -> Result<()> {
    let mut action = unsafe { std::mem::zeroed::<libc::sigaction>() };
    if unsafe { libc::sigaction(libc::SIGCHLD, std::ptr::null(), &mut action) } < 0 {
        return Err(std::io::Error::last_os_error())
            .context("cannot inspect child ownership policy");
    }
    if action.sa_sigaction != libc::SIG_DFL || action.sa_flags & libc::SA_NOCLDWAIT != 0 {
        bail!(
            "external supervision requires default SIGCHLD ownership without automatic child reaping"
        );
    }
    Ok(())
}
#[cfg(unix)]
const FD_ENV: &str = "RNAA_INTERNAL_GUARDIAN_FD_V1";
#[cfg(unix)]
const DATA_ENV: &str = "RNAA_INTERNAL_GUARDIAN_DATA_FD_V1";
mod command;
pub use command::{GuardedCommand, GuardianLaunch};
#[cfg(unix)]
mod guardian;
#[cfg(unix)]
pub use guardian::{dispatch_guardian, supervise_guarded};
/// Working allowance for the small fresh guardian process, separate from its tool.
pub const GUARDIAN_MEMORY_BYTES: u64 = 32 * 1024 * 1024;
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
    Ok(pid == child.id() as i32
        && matches!(
            info.si_code,
            libc::CLD_EXITED | libc::CLD_KILLED | libc::CLD_DUMPED
        ))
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
    consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    let completion = observe(command, memory, check, consume, || Ok(()), None)?;
    if !completion.status.success() {
        bail!(
            "external tool failed ({}): {}",
            completion.status,
            String::from_utf8_lossy(&completion.diagnostic)
        );
    }
    Ok(completion.stats)
}
#[cfg(unix)]
struct Completion {
    stats: ProcessStats,
    status: std::process::ExitStatus,
    diagnostic: Vec<u8>,
}
#[cfg(unix)]
fn observe(
    command: &mut Command,
    memory: u64,
    check: &dyn Fn() -> Result<()>,
    mut consume: impl FnMut(&[u8]) -> Result<()>,
    after_spawn: impl FnOnce() -> Result<()>,
    output: Option<std::fs::File>,
) -> Result<Completion> {
    use std::os::{fd::AsRawFd, unix::process::CommandExt};
    check()?;
    require_child_ownership()?;
    let child = command
        .stdin(Stdio::null())
        .stdout(if output.is_some() {
            Stdio::null()
        } else {
            Stdio::piped()
        })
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
    after_spawn()?;
    let mut out = match output {
        Some(output) => output,
        None => std::fs::File::from(std::os::fd::OwnedFd::from(
            owned
                .child
                .stdout
                .take()
                .context("extractor stdout missing")?,
        )),
    };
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
    let mut missing_memory_since: Option<Instant> = None;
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
                Ok(bytes) => {
                    missing_memory_since = None;
                    bytes
                }
                Err(error) => {
                    done = exited(&owned.child)?;
                    // macOS can stop reporting task info shortly before the
                    // exit is waitable. Keep checking ownership/exit/deadline;
                    // a persistently unobservable live child is still refused.
                    if !done
                        && missing_memory_since
                            .get_or_insert_with(Instant::now)
                            .elapsed()
                            >= Duration::from_millis(100)
                    {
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
        if done {
            // Also cover exits confirmed during failed RSS inspection. Inherited
            // writers cannot hold completion open after their root has exited.
            // A fork racing the first group signal can introduce another writer
            // afterward. Keep stopping this group until both pipes reach EOF;
            // WNOWAIT still reserves its root PID, so group-ID reuse is excluded.
            unsafe {
                libc::kill(-owned.group, libc::SIGKILL);
            }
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
            check()?;
            return Ok(Completion {
                stats,
                status,
                diagnostic,
            });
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

#[cfg(not(unix))]
pub fn supervise_guarded(
    _tool: &GuardedCommand,
    _launcher: &GuardianLaunch,
    _keepalive: &[&std::fs::File],
    _memory: u64,
    _timeout: Duration,
    _check: &dyn Fn() -> Result<()>,
    _consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    bail!("guarded extraction is qualified only on Linux and macOS");
}
#[cfg(not(unix))]
pub fn dispatch_guardian() -> Option<Result<()>> {
    None
}
