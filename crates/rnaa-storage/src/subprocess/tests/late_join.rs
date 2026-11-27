//! Model a writer entering the owned group after its first shutdown signal.
use super::observe_tool;
use crate::Fence;
use anyhow::{Context, Result, bail};
use std::{
    io::{Read, Write},
    os::{
        fd::{AsFd, OwnedFd},
        unix::net::UnixStream,
    },
    process::{Child, Stdio},
    time::{Duration, Instant},
};

const TEST: &str = "subprocess::tests::late_join::late_group_join_worker";
const WORKER: &str = "RNAA_LATE_GROUP_JOIN_WORKER";
const SENTINEL_KILLED: &str = "owned group killed the sentinel";
const WRITER_KILLED: &str = "owned group killed the late writer";

#[test]
fn exited_group_is_stopped_again_when_a_late_writer_keeps_its_pipes_open() -> Result<()> {
    let mut command = rnaa_runtime::test_wait::test_command(TEST)?;
    command.env(WORKER, "root");
    let start = Instant::now();
    let mut stdout = Vec::new();
    let outcome = observe_tool(
        command,
        &Fence::unthrottled(&|| {
            if start.elapsed() > Duration::from_secs(3) {
                bail!("late group writer deadline");
            }
            Ok(())
        }),
        |bytes| {
            stdout.extend_from_slice(bytes);
            Ok(())
        },
    )
    .with_context(|| String::from_utf8_lossy(&stdout).into_owned())?;
    assert!(outcome.status.success(), "{:?}", outcome.status);
    let stdout = std::str::from_utf8(&stdout)?;
    assert!(
        stdout.lines().any(|line| line == SENTINEL_KILLED),
        "{stdout}"
    );
    assert!(
        stdout.lines().any(|line| line == WRITER_KILLED),
        "missing late writer SIGKILL: {stdout}"
    );
    Ok(())
}

fn read_control(stream: &mut UnixStream, expected: u8) -> Result<()> {
    let mut message = [0];
    stream.read_exact(&mut message)?;
    assert_eq!(message, [expected]);
    Ok(())
}

fn spawn_worker(role: &str, process_group: i32, root_group: i32, input: Stdio) -> Result<Child> {
    use std::os::unix::process::CommandExt;
    Ok(rnaa_runtime::test_wait::test_command(TEST)?
        .env(WORKER, role)
        .env("RNAA_LATE_GROUP_ID", root_group.to_string())
        .stdin(input)
        .stdout(Stdio::inherit())
        .stderr(Stdio::inherit())
        .process_group(process_group)
        .spawn()?)
}

fn spawn_controlled(role: &str, root_group: i32) -> Result<(Child, UnixStream)> {
    let (parent, child) = UnixStream::pair()?;
    parent.set_read_timeout(Some(Duration::from_secs(5)))?;
    let worker = spawn_worker(role, 0, root_group, OwnedFd::from(child).into())?;
    Ok((worker, parent))
}

#[test]
fn late_group_join_worker() -> Result<()> {
    let Some(role) = std::env::var_os(WORKER) else {
        return Ok(());
    };
    if role == "root" {
        let group = i32::try_from(std::process::id())?;
        let (child, mut collector) = spawn_controlled("collector", group)?;
        read_control(&mut collector, b'R').context("collector did not reach readiness")?;
        // The outside collector retains both pipe ends, owns its children and
        // attests their actual exit signals after this supervised root exits.
        drop(child);
        std::process::exit(0);
    }
    let group: i32 = std::env::var("RNAA_LATE_GROUP_ID")?.parse()?;
    if role == "collector" {
        use std::os::unix::process::ExitStatusExt;
        let mut root = UnixStream::from(std::io::stdin().as_fd().try_clone_to_owned()?);
        let (mut writer, mut control) = spawn_controlled("writer", group)?;
        let mut sentinel = spawn_worker("sentinel", group, group, Stdio::null())?;
        read_control(&mut control, b'R').context("writer did not reach readiness")?;
        root.write_all(b"R")?;
        // The sentinel is inside the owned group. Observe its real SIGKILL
        // before allowing the outside writer to join. This uses OS lifecycle,
        // not assumptions about the number/order of supervisor check callbacks.
        let first = sentinel.wait()?;
        if first.signal() != Some(libc::SIGKILL) {
            bail!("sentinel did not observe owned group shutdown: {first}");
        }
        println!("{SENTINEL_KILLED}");
        control.write_all(b"J")?;
        let status = writer.wait()?;
        if status.signal() != Some(libc::SIGKILL) {
            bail!("late writer did not observe owned group shutdown: {status}");
        }
        println!("{WRITER_KILLED}");
        return Ok(());
    }
    if role == "writer" {
        assert_ne!(unsafe { libc::getpgrp() }, group);
        let mut collector = UnixStream::from(std::io::stdin().as_fd().try_clone_to_owned()?);
        collector.write_all(b"R")?;
        read_control(&mut collector, b'J').context("collector did not release writer")?;
        if unsafe { libc::setpgid(0, group) } < 0 {
            return Err(std::io::Error::last_os_error()).context("cannot join reserved root group");
        }
    } else {
        assert_eq!(role, "sentinel");
        assert_eq!(unsafe { libc::getpgrp() }, group);
    }
    // Only the supervisor's continued group shutdown can close these pipes.
    rnaa_runtime::test_wait::park_forever()
}
