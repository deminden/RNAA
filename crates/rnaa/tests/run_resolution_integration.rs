//! Run resolves its selectors before any ingest reader demands an active cohort.
#[path = "support/commands.rs"]
mod commands;
use commands::{command, success};
use rnaa_core::Database;
use std::fs;

#[test]
fn fresh_run_enters_resolution_before_reconciliation_requires_a_cohort() {
    let root = tempfile::tempdir().unwrap();
    success(root.path(), &["init"]);
    let metadata = root.path().join("metadata.tsv");
    fs::write(&metadata, "run_accession\tcondition\nSRR1\tA\n").unwrap();
    success(
        root.path(),
        &["add", "--metadata", metadata.to_str().unwrap()],
    );
    let db = Database::open(root.path()).unwrap();
    assert!(db.active_cohort().unwrap().is_none());
    assert!(db.list_active_runs().is_err());
    // No accession means the resolver fails locally, without network access.
    // Its durable attempt proves run reached the resolver before ingest readers.
    let output = command(root.path(), &["run", "--no-download"]);
    assert!(!output.status.success());
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(error.contains("no inputs found"), "{error}");
    assert!(!error.contains("cohort has not been resolved"), "{error}");
    let jobs = db.list_job_attempts(100).unwrap();
    assert_eq!(jobs.len(), 1);
    assert_eq!(jobs[0].stage, "resolve");
    assert_eq!(jobs[0].state, "FAILED");
    assert!(db.list_runs().unwrap().is_empty());
    assert!(db.list_artifacts().unwrap().is_empty());
    assert!(
        fs::read_dir(root.path().join("raw"))
            .unwrap()
            .next()
            .is_none()
    );
}
