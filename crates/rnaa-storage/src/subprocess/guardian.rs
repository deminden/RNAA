//! Fresh-process guardian. The extractor shares its group; lifeline EOF kills
//! that whole group, including the guardian. A bounded private reply authenticates
//! the native outcome before the parent can accept the intentional SIGKILL.
use super::{
    DATA_ENV, FD_ENV, GUARDIAN_MEMORY_BYTES, GuardedCommand, GuardianLaunch, MemoryObservation,
    ProcessStats, exited, nonblocking, observe,
};
use crate::error::{Condition, condition};
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use std::{
    fs::File,
    io::{ErrorKind, Read, Write},
    os::{
        fd::{AsRawFd, FromRawFd},
        unix::{net::UnixStream, process::CommandExt, process::ExitStatusExt},
    },
    process::{Command, Stdio},
    time::{Duration, Instant},
};
const ENVELOPE: usize = 64 * 1024;
const REPLY: usize = 4096;

fn private_pair() -> Result<(UnixStream, UnixStream)> {
    let (first, second) = UnixStream::pair()?;
    // Duplicating both endpoints keeps private transport out of the stdio slots,
    // including in an embedding process that deliberately closed stdin/stdout.
    let pair = (first.try_clone()?, second.try_clone()?);
    if pair.0.as_raw_fd() < 3 || pair.1.as_raw_fd() < 3 {
        bail!("guardian transport cannot alias standard descriptors");
    }
    Ok(pair)
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Envelope<T = GuardedCommand> {
    command: T,
    memory: u64,
    timeout_millis: u64,
    parent_pid: u32,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Reply {
    success: bool,
    code: Option<i32>,
    signal: Option<i32>,
    peak_observed_rss: u64,
    error: Option<String>,
    condition: Option<Condition>,
}

/// An authenticated unsuccessful exit of the native tool.
#[derive(Debug, thiserror::Error)]
#[error(
    "guarded external tool failed (code {code:?}, signal {signal:?}): native tool failed; {stderr}"
)]
pub struct GuardedToolExit {
    pub code: Option<i32>,
    pub signal: Option<i32>,
    pub stderr: String,
}

impl GuardedToolExit {
    /// Whether an error in the tool ended it, and not a request from outside.
    pub fn is_crash(&self) -> bool {
        matches!(
            self.signal,
            Some(libc::SIGSEGV | libc::SIGBUS | libc::SIGABRT | libc::SIGILL)
        )
    }
}

/// Retain the supplied kernel lock descriptions in BOTH guardian and native tool.
/// The qualified tool must preserve these descriptors. The owning reservation/pin
/// must outlive this call; its release must respect any surviving inherited owners.
pub fn supervise_guarded(
    tool: &GuardedCommand,
    launcher: &GuardianLaunch,
    keepalive: &[&File],
    memory: u64,
    timeout: Duration,
    fence: &crate::Fence<'_>,
    consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<ProcessStats> {
    if keepalive.is_empty() || keepalive.len() > 32 || memory == 0 || timeout.is_zero() {
        return Err(Condition::InvalidInput
            .with_message("guardian requires bounded limits and explicit ownership keepalives"));
    }
    let timeout_millis = u64::try_from(timeout.as_millis())?.max(1);
    let envelope = crate::util::serialize_json_checked(
        &Envelope {
            command: tool,
            memory,
            timeout_millis,
            parent_pid: std::process::id(),
        },
        Some(ENVELOPE as u64),
        fence,
    )?
    .into_bytes();
    if envelope.len() > ENVELOPE {
        return Err(
            Condition::ResourceRefused.with_message("guardian command exceeds its 64 KiB envelope")
        );
    }
    let private_keepalive = keepalive
        .iter()
        .map(|file| file.try_clone())
        .collect::<std::io::Result<Vec<_>>>()?;
    let (mut parent, remote) = private_pair()?;
    let (output, data_remote) = private_pair()?;
    enlarge_buffer(output.as_raw_fd(), libc::SO_RCVBUF);
    enlarge_buffer(data_remote.as_raw_fd(), libc::SO_SNDBUF);
    let command = guardian_command(launcher, &remote, &data_remote, &private_keepalive)?;
    parent.set_write_timeout(Some(Duration::from_millis(100)))?;
    parent.set_read_timeout(Some(Duration::from_millis(100)))?;
    let setup = Instant::now();
    let mut initial = (envelope.len() as u32).to_be_bytes().to_vec();
    initial.extend_from_slice(&envelope);
    let completion = observe(
        command,
        GUARDIAN_MEMORY_BYTES,
        fence,
        consume,
        || {
            // Closing the remote endpoints here leaves only the child's lifeline.
            drop(remote);
            drop(data_remote);
            send_startup(&mut parent, &initial, setup, timeout, fence)
        },
        File::from(std::os::fd::OwnedFd::from(output)),
    )?;
    let stats = read_reply(&mut parent, completion)?;
    fence.poll()?;
    Ok(stats)
}

/// Let the tool run ahead of its reader. The system may grant less, and the
/// default only costs more switches between the two.
fn enlarge_buffer(fd: std::os::fd::RawFd, direction: libc::c_int) {
    let bytes: libc::c_int = 1024 * 1024;
    // SAFETY: the descriptor is open and the value has the size it declares.
    unsafe {
        libc::setsockopt(
            fd,
            libc::SOL_SOCKET,
            direction,
            (&raw const bytes).cast(),
            std::mem::size_of_val(&bytes) as libc::socklen_t,
        );
    }
}

fn guardian_command(
    launcher: &GuardianLaunch,
    remote: &UnixStream,
    data_remote: &UnixStream,
    keepalive: &[File],
) -> Result<Command> {
    let remote_fd = remote.as_raw_fd();
    let data_fd = data_remote.as_raw_fd();
    let mut descriptors = Vec::new();
    for fd in [remote_fd, data_fd]
        .into_iter()
        .chain(keepalive.iter().map(|file| file.as_raw_fd()))
    {
        if fd < 3 {
            bail!("guardian ownership cannot alias standard descriptors");
        }
        let flags = unsafe { libc::fcntl(fd, libc::F_GETFD) };
        if flags < 0 {
            return Err(std::io::Error::last_os_error()).context("invalid guardian descriptor");
        }
        descriptors.push((fd, flags & !libc::FD_CLOEXEC));
    }
    let mut command = Command::new(&launcher.executable);
    command
        .args(&launcher.arguments)
        .stdout(Stdio::null())
        .env(FD_ENV, remote_fd.to_string())
        .env(DATA_ENV, data_fd.to_string());
    let parent_group = unsafe { libc::getpgrp() };
    // SAFETY: only async-signal-safe fcntl operations touch already-open private
    // descriptors after fork. The multithreaded parent's CLOEXEC flags stay intact.
    unsafe {
        command.pre_exec(move || {
            // observe initially creates a fresh group. Temporarily join the
            // parent's group so setsid can establish a private session/group.
            // This avoids orphaned-job SIGHUP/SIGCONT changing shutdown behavior
            // and keeps terminal signals under the parent's explicit control.
            if libc::setpgid(0, parent_group) < 0 || libc::setsid() < 0 {
                return Err(std::io::Error::last_os_error());
            }
            for &(fd, flags) in &descriptors {
                if libc::fcntl(fd, libc::F_SETFD, flags) < 0 {
                    return Err(std::io::Error::last_os_error());
                }
            }
            Ok(())
        });
    }
    Ok(command)
}

fn send_startup(
    parent: &mut UnixStream,
    mut bytes: &[u8],
    setup: Instant,
    timeout: Duration,
    fence: &crate::Fence<'_>,
) -> Result<()> {
    while !bytes.is_empty() {
        fence.poll()?;
        if setup.elapsed() >= timeout.min(Duration::from_secs(30)) {
            return Err(Condition::ResourceRefused.with_message("guardian startup timed out"));
        }
        match parent.write(bytes) {
            Ok(0) => bail!("guardian closed its startup socket"),
            Ok(n) => bytes = &bytes[n..],
            Err(e)
                if matches!(
                    e.kind(),
                    ErrorKind::WouldBlock | ErrorKind::TimedOut | ErrorKind::Interrupted
                ) => {}
            Err(e) => return Err(e).context("cannot initialize guardian"),
        }
    }
    Ok(())
}

fn read_reply(parent: &mut UnixStream, completion: super::Completion) -> Result<ProcessStats> {
    let mut response = Vec::new();
    parent
        .take((REPLY + 1) as u64)
        .read_to_end(&mut response)
        .context("guardian did not close its private reply socket")?;
    if response.len() > REPLY {
        bail!("guardian reply exceeds its allowance");
    }
    let reply: Reply = serde_json::from_slice(&response).with_context(|| {
        format!(
            "guardian exited without a complete outcome ({}): {}",
            completion.status,
            String::from_utf8_lossy(&completion.diagnostic)
        )
    })?;
    let diagnostic = String::from_utf8_lossy(&completion.diagnostic);
    if completion.status.signal() != Some(libc::SIGKILL) {
        bail!(
            "guardian did not terminate its group after reporting an outcome ({}): {diagnostic}",
            completion.status,
        );
    }
    if let Some(error) = reply.error {
        let error = anyhow::anyhow!("guarded external tool failed: {error}; {diagnostic}");
        return Err(match reply.condition {
            Some(condition) => crate::error::tag(error, condition),
            None => error,
        });
    }
    if !reply.success {
        return Err(GuardedToolExit {
            code: reply.code,
            signal: reply.signal,
            stderr: diagnostic.into_owned(),
        }
        .into());
    }
    Ok(ProcessStats {
        peak_observed_rss: reply.peak_observed_rss,
    })
}

struct GroupGuard;
impl Drop for GroupGuard {
    fn drop(&mut self) {
        // Only constructed after proving this fresh process is its group leader.
        // Its live PID reserves the group ID at the instant of this group kill.
        unsafe {
            if libc::kill(-libc::getpgrp(), libc::SIGKILL) < 0 {
                libc::_exit(125);
            }
            // A multithreaded embedding harness can receive SIGKILL on another
            // thread. Do not race delivery by exiting with an ordinary status.
            loop {
                libc::pause();
            }
        }
    }
}
fn alive(socket: &mut UnixStream, parent_pid: u32) -> Result<()> {
    // The kernel parent relationship cannot be satisfied by an unrelated reused
    // PID. This also detects death when another concurrent fork temporarily holds
    // an inherited lifeline endpoint before close-on-exec.
    if unsafe { libc::getppid() } as u32 != parent_pid {
        bail!("guardian's original parent exited");
    }
    let mut byte = [0_u8];
    match socket.read(&mut byte) {
        Ok(0) => bail!("guardian parent lifeline closed"),
        Ok(_) => bail!("unexpected data on guardian parent lifeline"),
        Err(e) if matches!(e.kind(), ErrorKind::WouldBlock | ErrorKind::Interrupted) => Ok(()),
        Err(e) => Err(e).context("guardian parent lifeline failed"),
    }
}
fn native(envelope: Envelope, socket: &mut UnixStream, data: &File) -> Result<Reply> {
    super::require_child_ownership()?;
    nonblocking(socket.as_raw_fd())?;
    alive(socket, envelope.parent_pid)?;
    let started = Instant::now();
    let mut child = envelope
        .command
        .command()
        .stdin(Stdio::null())
        .stdout(Stdio::from(data.try_clone()?))
        .stderr(Stdio::inherit())
        .spawn()
        .context("cannot start guarded native tool")?;
    let mut memory = MemoryObservation::new(envelope.memory);
    loop {
        alive(socket, envelope.parent_pid)?;
        if started.elapsed() >= Duration::from_millis(envelope.timeout_millis) {
            return Err(
                Condition::ResourceRefused.with_message("guarded native tool deadline exceeded")
            );
        }
        if exited(&child)? {
            let status = child.wait()?;
            return Ok(Reply {
                success: status.success(),
                code: status.code(),
                signal: status.signal(),
                peak_observed_rss: memory.peak,
                error: None,
                condition: None,
            });
        }
        memory.sample(&child)?;
        std::thread::sleep(Duration::from_millis(10));
    }
}

/// Call before parsing arguments, initializing services or starting any workers.
/// Valid guardian mode terminates its own group after writing the native outcome;
/// ordinary invocations return `None` without opening or changing anything.
pub fn dispatch_guardian() -> Option<Result<()>> {
    let fd = std::env::var_os(FD_ENV)?;
    Some((|| {
        if unsafe { libc::getpid() != libc::getpgrp() } {
            bail!("guardian must own a fresh process group");
        }
        let _group = GroupGuard;
        let fd: i32 = fd
            .to_str()
            .context("invalid guardian descriptor")?
            .parse()?;
        if fd < 3 {
            bail!("guardian control cannot use a standard descriptor");
        }
        // This descriptor was inherited specifically by the self-exec launcher.
        // Mark only control CLOEXEC so the native tool cannot forge replies or
        // retain the parent's lifeline. Ownership descriptors intentionally stay.
        let flags = unsafe { libc::fcntl(fd, libc::F_GETFD) };
        if flags < 0 || unsafe { libc::fcntl(fd, libc::F_SETFD, flags | libc::FD_CLOEXEC) } < 0 {
            return Err(std::io::Error::last_os_error()).context("invalid guardian control socket");
        }
        let data_fd: i32 = std::env::var(DATA_ENV)
            .context("missing guardian data socket")?
            .parse()?;
        if data_fd < 3 || data_fd == fd {
            bail!("invalid guardian data descriptor");
        }
        let flags = unsafe { libc::fcntl(data_fd, libc::F_GETFD) };
        if flags < 0 || unsafe { libc::fcntl(data_fd, libc::F_SETFD, flags | libc::FD_CLOEXEC) } < 0
        {
            return Err(std::io::Error::last_os_error()).context("invalid guardian data socket");
        }
        let data = unsafe { File::from_raw_fd(data_fd) };
        let mut socket = unsafe { UnixStream::from_raw_fd(fd) };
        socket.set_read_timeout(Some(Duration::from_secs(30)))?;
        let mut length = [0_u8; 4];
        socket.read_exact(&mut length)?;
        let length = u32::from_be_bytes(length) as usize;
        if length > ENVELOPE {
            bail!("guardian command envelope exceeds its allowance");
        }
        let mut bytes = vec![0_u8; length];
        socket.read_exact(&mut bytes)?;
        let result = serde_json::from_slice::<Envelope>(&bytes)
            .context("invalid guardian command")
            .and_then(|envelope| {
                if envelope.memory == 0 || envelope.timeout_millis == 0 {
                    bail!("guardian limits must be positive");
                }
                native(envelope, &mut socket, &data)
            });
        let reply = match result {
            Ok(reply) => reply,
            Err(error) => Reply {
                success: false,
                code: None,
                signal: None,
                peak_observed_rss: 0,
                error: Some(error.to_string().chars().take(1024).collect()),
                condition: condition(&error),
            },
        };
        let bytes = serde_json::to_vec(&reply)?;
        if bytes.len() > REPLY {
            bail!("guardian reply exceeds its allowance");
        }
        socket.set_nonblocking(false)?;
        socket.set_write_timeout(Some(Duration::from_millis(100)))?;
        socket.write_all(&bytes)?;
        // The group guard now stops every inherited writer/native descendant,
        // even on errors or unwinding. Parent acceptance requires this reply.
        Ok(())
    })())
}
