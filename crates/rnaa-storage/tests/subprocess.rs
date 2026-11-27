//! OS process/fork tests run separately from core catalog/pin unit tests.
#![cfg(unix)]
use anyhow::Result;
use rnaa_storage::{
    Fence,
    error::{Condition, condition},
    subprocess::{GuardedCommand, GuardianLaunch, supervise_guarded},
};
use std::time::Duration;

#[test]
fn automatic_or_foreign_child_reaping_is_refused_before_spawn() -> Result<()> {
    for policy in ["ignore", "no-cld-wait", "handler"] {
        rnaa_runtime::test_wait::run_exact_test(
            "subprocess::child_ownership_policy_worker",
            "RNAA_CHILD_POLICY_TEST",
            policy,
        )?;
    }
    Ok(())
}

#[test]
fn child_ownership_policy_worker() -> Result<()> {
    let Some(policy) = std::env::var_os("RNAA_CHILD_POLICY_TEST") else {
        return Ok(());
    };
    extern "C" fn handler(_: libc::c_int) {}
    let mut action = unsafe { std::mem::zeroed::<libc::sigaction>() };
    action.sa_sigaction = match policy.to_str().unwrap() {
        "ignore" => libc::SIG_IGN,
        "no-cld-wait" => {
            action.sa_flags = libc::SA_NOCLDWAIT;
            libc::SIG_DFL
        }
        "handler" => handler as *const () as usize,
        _ => unreachable!(),
    };
    // Isolated process: no other test or normal child owner can observe this.
    unsafe {
        libc::sigemptyset(&mut action.sa_mask);
    }
    assert_eq!(
        unsafe { libc::sigaction(libc::SIGCHLD, &action, std::ptr::null_mut()) },
        0
    );
    let root = tempfile::tempdir()?;
    let marker = root.path().join("must-not-spawn");
    let proof = std::fs::File::create(root.path().join("owner"))?;
    proof.lock()?;
    let mut command = GuardedCommand::new("/bin/sh");
    command
        .args(["-c", "printf spawned > \"$1\"", "child-policy"])
        .arg(&marker);
    let error = supervise_guarded(
        &command,
        &GuardianLaunch::current()?,
        &[&proof],
        64 * 1024 * 1024,
        Duration::from_secs(1),
        &Fence::never(),
        |_| Ok(()),
    )
    .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InvalidConfiguration),
        "{error:#}"
    );
    assert!(!marker.exists());
    Ok(())
}

#[path = "subprocess/handoff.rs"]
mod handoff;
