//! Model a writer entering the owned group after its first shutdown signal.
use anyhow::{Context, Result, bail};
use rnaa_core::subprocess::supervise;
use std::{
    fs,
    path::Path,
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

const WORKER: &str = "RNAA_LATE_GROUP_JOIN_WORKER";

#[test]
fn exited_group_is_stopped_again_when_a_late_writer_keeps_its_pipes_open() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut command = Command::new(std::env::current_exe()?);
    command
        .args([
            "--exact",
            "subprocess::late_join::late_group_join_worker",
            "--nocapture",
        ])
        .env(WORKER, "root")
        .env("RNAA_LATE_GROUP_ROOT", root.path());
    let start = Instant::now();
    supervise(
        &mut command,
        64 * 1024 * 1024,
        &|| {
            if start.elapsed() > Duration::from_secs(3) {
                bail!(
                    "late group writer deadline; first stop observed={}",
                    root.path().join("first-signal").exists()
                );
            }
            Ok(())
        },
        |_| Ok(()),
    )?;
    assert_eq!(fs::read(root.path().join("first-signal"))?, b"SIGKILL");
    assert_eq!(
        fs::read(root.path().join("writer-status"))?,
        b"SIGKILL",
        "EOF must result from killing the joined writer, not a failed group transition"
    );
    Ok(())
}

fn wait_file(root: &Path, name: &str) -> Result<()> {
    let start = Instant::now();
    while !root.join(name).exists() {
        if !root.exists() || start.elapsed() > Duration::from_secs(5) {
            bail!("controlled writer lost its owner");
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    Ok(())
}

fn spawn_worker(role: &str, process_group: i32, root_group: i32) -> Result<Child> {
    use std::os::unix::process::CommandExt;
    Ok(Command::new(std::env::current_exe()?)
        .args([
            "--exact",
            "subprocess::late_join::late_group_join_worker",
            "--nocapture",
        ])
        .env(WORKER, role)
        .env("RNAA_LATE_GROUP_ID", root_group.to_string())
        .stdin(Stdio::null())
        .stdout(Stdio::inherit())
        .stderr(Stdio::inherit())
        .process_group(process_group)
        .spawn()?)
}

#[test]
fn late_group_join_worker() -> Result<()> {
    let Some(role) = std::env::var_os(WORKER) else {
        return Ok(());
    };
    let root = std::env::var_os("RNAA_LATE_GROUP_ROOT").context("missing controlled root")?;
    let root = Path::new(&root);
    if role == "root" {
        let group = i32::try_from(std::process::id())?;
        let child = spawn_worker("collector", 0, group)?;
        wait_file(root, "ready")?;
        // The outside collector retains both pipe ends, owns its children and
        // attests their actual exit signals after this supervised root exits.
        drop(child);
        std::process::exit(0);
    }
    let group: i32 = std::env::var("RNAA_LATE_GROUP_ID")?.parse()?;
    if role == "collector" {
        use std::os::unix::process::ExitStatusExt;
        let mut writer = spawn_worker("writer", 0, group)?;
        let mut sentinel = spawn_worker("sentinel", group, group)?;
        wait_file(root, "writer-ready")?;
        fs::write(root.join("ready"), b"ready")?;
        // The sentinel is inside the owned group. Observe its real SIGKILL
        // before allowing the outside writer to join. This uses OS lifecycle,
        // not assumptions about the number/order of supervisor check callbacks.
        let first = sentinel.wait()?;
        if first.signal() != Some(libc::SIGKILL) {
            bail!("sentinel did not observe owned group shutdown: {first}");
        }
        fs::write(root.join("first-signal"), b"SIGKILL")?;
        fs::write(root.join("join"), b"join")?;
        let status = writer.wait()?;
        fs::write(
            root.join("writer-status"),
            if status.signal() == Some(libc::SIGKILL) {
                b"SIGKILL".as_slice()
            } else {
                b"unexpected exit".as_slice()
            },
        )?;
        return Ok(());
    }
    if role == "writer" {
        assert_ne!(unsafe { libc::getpgrp() }, group);
        fs::write(root.join("writer-ready"), b"ready")?;
        wait_file(root, "join")?;
        if unsafe { libc::setpgid(0, group) } < 0 {
            return Err(std::io::Error::last_os_error()).context("cannot join reserved root group");
        }
    } else {
        assert_eq!(role, "sentinel");
        assert_eq!(unsafe { libc::getpgrp() }, group);
    }
    // Natural EOF cannot satisfy the owner's three-second bound. Its continued
    // group shutdown must kill the writer that joins after the first signal.
    std::thread::sleep(Duration::from_secs(30));
    bail!("pipe writer survived owned group shutdown")
}
