//! Bounded nonblocking supervision; error/cancellation kills and joins the child.
#[cfg(unix)]
use crate::error::Condition;
#[cfg(unix)]
use anyhow::Context;
use anyhow::Result;
use std::time::Duration;
#[cfg(unix)]
use std::{
    io::{ErrorKind, Read},
    process::{Child, Command, Stdio},
    time::Instant,
};

const CAPTURE: usize = 64 * 1024;
/// Bytes read from the tool at once.
#[cfg(unix)]
const DATA: usize = 256 * 1024;
/// Longest wait for data before looking at the child and the caller again.
#[cfg(unix)]
const OBSERVE_INTERVAL: Duration = Duration::from_millis(5);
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
        return Err(Condition::InvalidConfiguration.with_message(
            "external supervision requires default SIGCHLD ownership without automatic child reaping",
        ));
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
pub use guardian::{GuardedToolExit, dispatch_guardian, supervise_guarded};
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
impl OwnedChild {
    fn stop_group(&self) {
        unsafe {
            libc::kill(-self.group, libc::SIGKILL);
        }
    }
}
#[cfg(unix)]
impl Drop for OwnedChild {
    fn drop(&mut self) {
        // The tool's native threads are part of this process. A separate process
        // group also prevents inherited pipe writers surviving failed attempts.
        if !self.finished {
            self.stop_group();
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
/// Return as soon as one of the open descriptors has data or reaches its end.
#[cfg(unix)]
fn wait_readable(open: &[std::os::fd::RawFd]) -> Result<()> {
    let mut polled = [libc::pollfd {
        fd: -1,
        events: libc::POLLIN,
        revents: 0,
    }; 2];
    for (slot, &fd) in polled.iter_mut().zip(open) {
        slot.fd = fd;
    }
    let milliseconds = OBSERVE_INTERVAL.as_millis() as libc::c_int;
    // SAFETY: the array outlives the call, and negative descriptors are ignored.
    let result = unsafe { libc::poll(polled.as_mut_ptr(), polled.len() as _, milliseconds) };
    if result < 0 {
        let error = std::io::Error::last_os_error();
        if error.kind() != ErrorKind::Interrupted {
            return Err(error).context("cannot wait for extractor output");
        }
    }
    Ok(())
}
#[cfg(target_os = "linux")]
fn rss(pid: u32) -> Result<u64> {
    resident(pid).map(|[total, _]| total)
}
/// Resident memory, in total and of file mappings such as the executable.
#[cfg(target_os = "linux")]
fn resident(pid: u32) -> Result<[u64; 2]> {
    let path = format!("/proc/{pid}/statm");
    let mut data = String::new();
    std::fs::File::open(path)?
        .take(1024)
        .read_to_string(&mut data)?;
    let mut pages = data.split_whitespace().skip(1).map(str::parse::<u64>);
    let size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    if size <= 0 {
        anyhow::bail!("cannot determine extractor RSS page size");
    }
    let mut bytes = || -> Result<u64> {
        pages
            .next()
            .context("missing extractor RSS")??
            .checked_mul(size as u64)
            .context("extractor RSS overflows")
    };
    Ok([bytes()?, bytes()?])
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
    anyhow::bail!("extractor supervision is qualified only on Linux and macOS");
}

/// Current resident memory of this process, when the platform reports it.
pub fn current_process_rss() -> Option<u64> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        rss(std::process::id()).ok().filter(|&bytes| bytes != 0)
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        None
    }
}

/// Resident memory of this process without the code pages of its executable,
/// where the platform tells them apart. A debug build can map over 64 MiB of code.
pub fn current_process_data_rss() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        let [total, files] = resident(std::process::id()).ok()?;
        total.checked_sub(files).filter(|&bytes| bytes != 0)
    }
    #[cfg(not(target_os = "linux"))]
    {
        current_process_rss()
    }
}

/// Peak resident memory since process start on the supported calibration hosts.
pub fn current_process_peak_rss() -> Option<u64> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
        if unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } != 0 {
            return None;
        }
        let peak = u64::try_from(unsafe { usage.assume_init() }.ru_maxrss).ok()?;
        let bytes = if cfg!(target_os = "linux") {
            peak.checked_mul(1024)?
        } else {
            peak
        };
        Some(bytes).filter(|&bytes| bytes != 0)
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        None
    }
}

/// How the refusal of a tool that outgrew its memory begins. The refusal passes
/// through the guardian process as text.
pub const OVER_MEMORY: &str = "external tool exceeded its memory allowance";

#[cfg(unix)]
struct MemoryObservation {
    limit: u64,
    missing_since: Option<Instant>,
    peak: u64,
}

#[cfg(unix)]
impl MemoryObservation {
    fn new(limit: u64) -> Self {
        Self {
            limit,
            missing_since: None,
            peak: 0,
        }
    }

    /// A failed task lookup can precede a waitable exit. Allow a short gap
    /// while the supervisor continues to check cancellation and ownership.
    fn sample(&mut self, child: &Child) -> Result<bool> {
        match rss(child.id()) {
            Ok(bytes) => {
                self.missing_since = None;
                self.peak = self.peak.max(bytes);
                if bytes > self.limit {
                    return Err(Condition::ResourceRefused.with_message(format_args!(
                        "{OVER_MEMORY}: {bytes} bytes observed, {} allowed",
                        self.limit
                    )));
                }
                Ok(false)
            }
            Err(error) => {
                let done = exited(child)?;
                if !done
                    && self
                        .missing_since
                        .get_or_insert_with(Instant::now)
                        .elapsed()
                        >= Duration::from_millis(100)
                {
                    return Err(error);
                }
                Ok(done)
            }
        }
    }
}

#[cfg(unix)]
struct Completion {
    status: std::process::ExitStatus,
    diagnostic: Vec<u8>,
}
#[cfg(unix)]
fn observe(
    mut command: Command,
    memory: u64,
    fence: &crate::Fence<'_>,
    mut consume: impl FnMut(&[u8]) -> Result<()>,
    after_spawn: impl FnOnce() -> Result<()>,
    mut output: std::fs::File,
) -> Result<Completion> {
    use std::os::{fd::AsRawFd, unix::process::CommandExt};
    fence.check_now()?;
    require_child_ownership()?;
    let child = command
        .stdin(Stdio::null())
        .stderr(Stdio::piped())
        .process_group(0)
        .spawn()
        .context("cannot start external tool")?;
    drop(command);
    let group = i32::try_from(child.id()).context("invalid extractor process ID")?;
    let mut owned = OwnedChild {
        child,
        group,
        finished: false,
    };
    after_spawn()?;
    let mut err = owned
        .child
        .stderr
        .take()
        .context("extractor stderr missing")?;
    nonblocking(output.as_raw_fd())?;
    nonblocking(err.as_raw_fd())?;
    let mut data = vec![0_u8; DATA];
    let mut buffer = [0_u8; CAPTURE];
    let mut diagnostic = Vec::new();
    let (mut out_eof, mut err_eof) = (false, false);
    let mut done = false;
    let mut next_memory = Instant::now();
    let mut memory = MemoryObservation::new(memory);
    loop {
        fence.poll()?;
        if !done {
            done = exited(&owned.child)?;
        }
        if !done && Instant::now() >= next_memory {
            done = memory.sample(&owned.child)?;
            next_memory = Instant::now() + Duration::from_millis(20);
        }
        if done {
            // Also cover exits confirmed during failed RSS inspection. Inherited
            // writers cannot hold completion open after their root has exited.
            // A fork racing the first group signal can introduce another writer
            // afterward. Keep stopping this group until both pipes reach EOF;
            // WNOWAIT still reserves its root PID, so group-ID reuse is excluded.
            owned.stop_group();
        }
        let mut progressed = false;
        if !out_eof {
            match output.read(&mut data) {
                Ok(0) => out_eof = true,
                Ok(n) => {
                    consume(&data[..n])?;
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
            owned.stop_group();
            let status = owned.child.wait()?;
            owned.finished = true;
            fence.poll()?;
            return Ok(Completion { status, diagnostic });
        }
        if !progressed {
            if out_eof && err_eof {
                std::thread::sleep(OBSERVE_INTERVAL);
            } else {
                // Sleeping here would limit the tool to one socket buffer of
                // output for each interval.
                let open = [
                    (!out_eof).then(|| output.as_raw_fd()),
                    (!err_eof).then(|| err.as_raw_fd()),
                ];
                wait_readable(&open.into_iter().flatten().collect::<Vec<_>>())?;
            }
        }
    }
}
#[cfg(not(unix))]
pub fn supervise_guarded(
    _tool: &GuardedCommand,
    _launcher: &GuardianLaunch,
    _keepalive: &[&std::fs::File],
    _memory: u64,
    _timeout: Duration,
    _fence: &crate::Fence<'_>,
    _consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    anyhow::bail!("guarded extraction is qualified only on Linux and macOS");
}
#[cfg(not(unix))]
pub fn dispatch_guardian() -> Option<Result<()>> {
    None
}

#[cfg(all(test, unix))]
mod tests;
