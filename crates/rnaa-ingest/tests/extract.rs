//! Project-backed extractor tests in an isolated subprocess namespace.
#![cfg(unix)]
use anyhow::{Context, Result, bail};
use rnaa_ingest::extract::XsraOptions;
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord, RunState, subprocess as child,
};
use std::{fs, path::Path, time::Duration};

#[path = "support/archive.rs"]
mod archive_fixture;
#[path = "extract/owned.rs"]
mod owned;
#[path = "support/run.rs"]
mod test_support;

fn guardian_launcher() -> Result<child::GuardianLaunch> {
    Ok(child::GuardianLaunch {
        executable: std::env::current_exe()?,
        arguments: vec![
            "--exact".into(),
            "extract::guardian_worker".into(),
            "--nocapture".into(),
        ],
    })
}

fn fake_tool(root: &Path) -> Result<XsraOptions> {
    use std::os::unix::fs::PermissionsExt;
    let exe = root.join("xsra");
    fs::write(
        &exe,
        "#!/bin/sh\ncase \"$1\" in\n--version) printf 'xsra 0.2.29\\n';;\ndescribe) printf '{\"total_spots\":2}';;\ndump) for last do :; done; /bin/cat \"$last\";;\nesac\n",
    )?;
    fs::set_permissions(&exe, fs::Permissions::from_mode(0o700))?;
    Ok(XsraOptions {
        executable: exe,
        guardian: Some(guardian_launcher()?),
        max_output_bytes: 1024 * 1024,
        timeout: Duration::from_secs(5),
        ..XsraOptions::from_config(&rnaa_storage::ExtractionConfig::default())?
    })
}

fn run(layout: LibraryLayout) -> RunRecord {
    test_support::run_record("project", "RUN1", layout, RunState::Verified)
}
const SINGLE: &[u8] = b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.0\nTGCA\n+\nJJJJ\n";
const PAIRED: &[u8] = b"@archive.1.1\nACGT\n+\nIIII\n@archive.1.3\nTGCA\n+\nIIII\n@archive.2.1\nACGT\n+\nJJJJ\n@archive.2.3\nTGCA\n+\nJJJJ\n";

#[cfg(unix)]
#[test]
fn guardian_worker() -> Result<()> {
    if let Some(result) = child::dispatch_guardian() {
        return result;
    }
    Ok(())
}
