use super::{Completion, observe};
use crate::{Fence, error::condition};
use anyhow::{Context, Result, bail};
use std::{
    fs::File,
    os::{fd::OwnedFd, unix::net::UnixStream},
    process::{Command, Stdio},
    sync::OnceLock,
    time::{Duration, Instant},
};

mod late_join;

fn observe_tool(
    mut command: Command,
    fence: &Fence<'_>,
    consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<Completion> {
    let (reader, writer) = UnixStream::pair()?;
    command.stdout(Stdio::from(OwnedFd::from(writer)));
    observe(
        command,
        64 * 1024 * 1024,
        fence,
        consume,
        || Ok(()),
        File::from(OwnedFd::from(reader)),
    )
}

#[test]
fn stopped_child_stays_owned_until_cancelled() -> Result<()> {
    let stopped = OnceLock::new();
    let start = Instant::now();
    let mut command = Command::new("/bin/sh");
    command.args(["-c", "printf '%s\\n' \"$$\"; kill -STOP \"$$\"; exit 1"]);
    let mut bytes = Vec::new();
    let outcome = observe_tool(
        command,
        &Fence::unthrottled(&|| {
            if stopped
                .get()
                .is_some_and(|start: &Instant| start.elapsed() > Duration::from_millis(150))
            {
                return Err(crate::error::Condition::Cancelled.into());
            }
            if start.elapsed() > Duration::from_secs(3) {
                bail!("stopped tool test did not observe and cancel the child");
            }
            Ok(())
        }),
        |chunk| {
            bytes.extend_from_slice(chunk);
            if stopped.get().is_none() && bytes.ends_with(b"\n") {
                let pid: i32 = std::str::from_utf8(&bytes)?.trim().parse()?;
                // The observer still owns this unreaped, long-lived child.
                assert_eq!(unsafe { libc::kill(pid, libc::SIGSTOP) }, 0);
                stopped.set(Instant::now()).unwrap();
            }
            Ok(())
        },
    );
    let error = outcome
        .err()
        .context("stopped child was accepted as exited")?;
    assert_eq!(
        condition(&error),
        Some(crate::error::Condition::Cancelled),
        "{error:#}"
    );
    assert!(start.elapsed() < Duration::from_secs(3));
    Ok(())
}

#[test]
fn a_fast_tool_is_not_limited_to_one_buffer_for_each_observation() -> Result<()> {
    const BYTES: usize = 32 * 1024 * 1024;
    let mut command = Command::new("head");
    command.args(["-c", &BYTES.to_string(), "/dev/zero"]);
    let started = Instant::now();
    let mut received = 0;
    let outcome = observe_tool(command, &Fence::never(), |chunk| {
        received += chunk.len();
        Ok(())
    })?;
    assert!(outcome.status.success());
    assert_eq!(received, BYTES);
    // Sleeping between small socket buffers took about 20 seconds.
    assert!(
        started.elapsed() < Duration::from_secs(8),
        "{:?}",
        started.elapsed()
    );
    Ok(())
}
