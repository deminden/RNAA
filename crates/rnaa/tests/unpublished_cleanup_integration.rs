//! Unpublished diagnostic cleanup must preserve real current scientific results.
use crate::support::catalog::generation_entry;
use crate::support::commands;
use crate::support::recovery_fixture as fixture;
use commands::{
    assert_failure_condition, command, fails_with_condition, success, unpublished_gc as gc,
};
use fixture::{Source, head, setup};
use rnaa_storage::{
    Database,
    error::Condition,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
};
use std::fs;

fn failed_generation(db: &Database) -> GenerationHead {
    let mut lease = JobLease::try_acquire(db, rnaa_storage::jobs::JobStage::Deseq2, None, &[])
        .unwrap()
        .unwrap();
    let owned = lease.database();
    owned.set_job_request(&"a".repeat(64)).unwrap();
    let mut generation = Generation::begin(&owned, OutputGroup::De).unwrap();
    let path = generation.head().payload_path.join("partial.tsv");
    fs::write(&path, b"partial").unwrap();
    generation.seal(&[path], &"a".repeat(64)).unwrap();
    let head = generation.head().clone();
    drop(generation);
    lease
        .finish(
            JobOutcome::Failed,
            Some("native test failure after sealing"),
        )
        .unwrap();
    drop(lease);
    head
}
#[test]
fn native_preview_trash_restore_and_purge_never_publish_unfinished_results_or_damage_counts() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let source = Source::new();
    let (_paths, db) = setup(root, Some(&source), "both");
    let current = head(&db, OutputGroup::Quant);
    let before = fs::read(current.payload_path.parent().unwrap().join("seal.json")).unwrap();
    let failed = failed_generation(&db);
    let original = fs::read(failed.payload_path.parent().unwrap().join("seal.json")).unwrap();
    let preview = gc(root, &[]);
    assert_eq!(preview["schema_version"], 1);
    assert_eq!(generation_entry(&preview, &failed)["action"], "trash");
    assert!(failed.payload_path.exists());
    assert_eq!(
        generation_entry(
            &gc(root, &["--apply", "--trash-days", "0", "--purge-expired"]),
            &failed
        )["state"],
        "TRASHED"
    );
    assert!(!failed.payload_path.exists());
    let usage = commands::json_output(root, &["storage", "usage"]);
    assert!(
        usage["categories"]["unpublished_trash"]["logical_bytes"]
            .as_u64()
            .unwrap()
            > 7
    );
    success(root, &["storage", "generations", "unpublished", "status"]);
    success(
        root,
        &[
            "storage",
            "generations",
            "unpublished",
            "restore",
            &failed.generation_id,
        ],
    );
    assert_eq!(
        fs::read(failed.payload_path.parent().unwrap().join("seal.json")).unwrap(),
        original
    );
    assert!(
        db.committed_generation_head(&failed.generation_id)
            .unwrap()
            .is_none()
    );
    assert_eq!(head(&db, OutputGroup::Quant), current);
    assert_eq!(
        generation_entry(&gc(root, &["--apply", "--trash-days", "0"]), &failed)["state"],
        "TRASHED"
    );
    assert_eq!(
        generation_entry(&gc(root, &["--apply", "--purge-expired"]), &failed)["state"],
        "PURGED"
    );
    fails_with_condition(
        root,
        &[
            "storage",
            "generations",
            "unpublished",
            "restore",
            &failed.generation_id,
        ],
        Condition::InvalidInput,
    );
    assert_eq!(head(&db, OutputGroup::Quant), current);
    assert!(db.verify_generation_head(&current).unwrap());
    assert_eq!(
        fs::read(current.payload_path.parent().unwrap().join("seal.json")).unwrap(),
        before
    );
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), current);
}
#[test]
fn unpublished_cli_reports_live_pins_and_invalid_candidates_without_deleting_them() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let source = Source::new();
    let (_paths, db) = setup(root, Some(&source), "both");
    let failed = failed_generation(&db);
    let pin = rnaa_storage::generations::GenerationStorePin::acquire(
        db.path(),
        &rnaa_storage::Fence::never(),
    )
    .unwrap();
    let metrics = root.join("cleanup-busy.json");
    let output = command(
        root,
        &[
            "--metrics-json",
            metrics.to_str().unwrap(),
            "storage",
            "generations",
            "unpublished",
            "gc",
            "--apply",
        ],
    );
    assert_failure_condition(output.status, &metrics, Condition::ResourceRefused);
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["busy"], true);
    drop(pin);
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(root.join("rnaa.toml"), failed.payload_path.join("alias"))
            .unwrap();
        let output = command(
            root,
            &["storage", "generations", "unpublished", "gc", "--apply"],
        );
        assert!(!output.status.success());
        let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(generation_entry(&report, &failed)["action"], "held_invalid");
        assert!(!report["errors"].as_array().unwrap().is_empty());
    }
    assert!(failed.payload_path.exists());
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
}
