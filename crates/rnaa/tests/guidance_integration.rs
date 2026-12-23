//! What commands say when there is nothing to do or a setting is in the way.
use crate::support::commands::{command, success};
use crate::support::project::run_record;
use rnaa_storage::{Database, ProjectConfig, state::RunState};
use std::path::Path;

fn refused(root: &Path, args: &[&str], message: &str) {
    let output = command(root, args);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{args:?} succeeded");
    assert!(stderr.contains(message), "{args:?}: {stderr}");
}

#[test]
fn commands_without_runs_say_so_before_preparing_a_reference() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    refused(root, &["status"], "no RNAA project at");
    success(root, &["init"]);
    // An unreachable reference proves that none of these tried to fetch one.
    refused(root, &["quant"], "the project has no runs");
    for stage in ["normalize", "deseq2", "corr"] {
        refused(root, &[stage], "run `rnaa quant` first");
    }
    let output = command(root, &["download"]);
    assert!(output.status.success());
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "download\tno_runs\n"
    );
    let db = Database::open(root).unwrap();
    assert!(
        db.generation_heads().unwrap().is_empty(),
        "a reference was prepared"
    );
}

#[test]
fn runs_waiting_for_trimming_are_not_reported_as_excluded() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    success(root, &["init"]);
    let mut config = ProjectConfig::load(&root.join("rnaa.toml")).unwrap();
    config.quant.preprocess = true;
    config.save(&root.join("rnaa.toml")).unwrap();
    let db = Database::open(root).unwrap();
    db.upsert_runs(&[run_record(
        db.project_id(),
        "STUDY",
        "RUN1",
        RunState::Verified,
    )])
    .unwrap();
    let output = command(root, &["status"]);
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("VERIFIED\t1"), "{stdout}");
    assert!(stdout.contains("runs_skipped_qc\t0"), "{stdout}");
}
