//! Scoped controls for fake native execution and immediate cleanup assertions.
use anyhow::{Context, Result, bail};
use rnaa_core::{generations::GenerationHead, subprocess as child};
use std::time::{Duration, Instant};

// These cases assert immediate maintenance exclusion after extraction unwinds.
// In a shared harness an unrelated concurrent fork can retain this project's
// CLOEXEC descriptors until exec. Keep the exact assertions in a fresh process,
// where no other case can inherit its pins, rather than adding sleeps/retries.
pub(super) fn isolated_maintenance_case(name: &str) -> Result<bool> {
    const WORKER: &str = "RNAA_EXTRACT_MAINTENANCE_CASE";
    const ENTRY: &str = "RNAA_EXTRACT_MAINTENANCE_ENTRY";
    if std::env::var_os(WORKER).as_deref() == Some(std::ffi::OsStr::new(name)) {
        let entry = std::env::var_os(ENTRY).context("missing isolated test entry receipt")?;
        std::fs::write(entry, name)?;
        return Ok(true);
    }
    let receipt = tempfile::tempdir()?;
    let entry = receipt.path().join("entered");
    let mut command = std::process::Command::new(std::env::current_exe()?);
    command
        .args(["--exact", &format!("extract::{name}"), "--nocapture"])
        .env(WORKER, name)
        .env(ENTRY, &entry);
    let started = Instant::now();
    let mut output = Vec::new();
    child::supervise(
        &mut command,
        512 * 1024 * 1024,
        &|| {
            if started.elapsed() >= Duration::from_secs(60) {
                bail!("isolated extraction test exceeded its outer deadline");
            }
            Ok(())
        },
        |chunk| {
            if output.len().saturating_add(chunk.len()) > 64 * 1024 {
                bail!("isolated extraction test exceeded its diagnostic allowance");
            }
            output.extend_from_slice(chunk);
            Ok(())
        },
    )
    .with_context(|| {
        format!(
            "isolated extraction case {name}: {}",
            String::from_utf8_lossy(&output)
        )
    })?;
    if std::fs::read(&entry)
        .with_context(|| format!("isolated extraction case {name} did not enter its test"))?
        != name.as_bytes()
    {
        bail!("isolated extraction test entry differs from its requested case");
    }
    Ok(false)
}

#[test]
fn an_unknown_isolated_case_cannot_pass_by_running_zero_tests() -> Result<()> {
    let error = isolated_maintenance_case("__rnaa_missing_extraction_case__")
        .expect_err("a zero-test child must not satisfy an isolated case");
    assert!(
        format!("{error:#}").contains("did not enter its test"),
        "{error:#}"
    );
    Ok(())
}

pub(super) fn quote(path: &std::path::Path) -> String {
    format!("'{}'", path.display().to_string().replace('\'', "'\\''"))
}
pub(super) fn wait_for(path: &std::path::Path) -> Result<()> {
    let start = Instant::now();
    while !path.exists() {
        if start.elapsed() > Duration::from_secs(5) {
            bail!("fake extractor did not reach its controlled boundary");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    Ok(())
}

// A missing handshake can mean extraction returned before the fake tool ran.
// Keep that actual error instead of masking it with only the helper's timeout.
pub(super) fn check_control(
    control: Result<()>,
    extraction: &Result<GenerationHead>,
) -> Result<()> {
    control.with_context(|| match extraction {
        Err(error) => format!("extraction ended before test control completed: {error:#}"),
        Ok(head) => format!(
            "extraction completed generation {} before test control completed",
            head.generation_id
        ),
    })
}
