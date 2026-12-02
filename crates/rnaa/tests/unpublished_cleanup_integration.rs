//! Unpublished diagnostic cleanup must preserve real current scientific results.
use crate::support::catalog::{generation_entry, read_seal};
use crate::support::commands;
use crate::support::recovery_fixture as fixture;
use commands::{
    assert_failure_condition, command, fails_with_condition, success, unpublished_gc as gc,
};
use fixture::{head, remote_project};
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
    let (temp, _source, _paths, db) = remote_project("both");
    let root = temp.path();
    let current = head(&db, OutputGroup::Quant);
    let before = read_seal(&current);
    let failed = failed_generation(&db);
    let original = read_seal(&failed);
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
    let restore = [
        "storage",
        "generations",
        "unpublished",
        "restore",
        &failed.generation_id,
    ];
    success(root, &restore);
    assert_eq!(read_seal(&failed), original);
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
    fails_with_condition(root, &restore, Condition::InvalidInput);
    assert_eq!(head(&db, OutputGroup::Quant), current);
    assert!(db.verify_generation_head(&current).unwrap());
    assert_eq!(read_seal(&current), before);
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), current);
}
#[test]
fn unpublished_cli_reports_live_pins_and_invalid_candidates_without_deleting_them() {
    let (temp, _source, _paths, db) = remote_project("both");
    let root = temp.path();
    let failed = failed_generation(&db);
    let pin = rnaa_storage::generations::GenerationStorePin::acquire(
        db.path(),
        &rnaa_storage::Fence::never(),
    )
    .unwrap();
    let metrics = root.join("cleanup-busy.json");
    let apply = ["storage", "generations", "unpublished", "gc", "--apply"];
    let output = crate::support::commands::measured_command(root, &metrics)
        .args(apply)
        .output()
        .unwrap();
    assert_failure_condition(output.status, &metrics, Condition::ResourceRefused);
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["busy"], true);
    drop(pin);
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(root.join("rnaa.toml"), failed.payload_path.join("alias"))
            .unwrap();
        let output = command(root, &apply);
        assert!(!output.status.success());
        let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(generation_entry(&report, &failed)["action"], "held_invalid");
        assert!(!report["errors"].as_array().unwrap().is_empty());
    }
    assert!(failed.payload_path.exists());
    crate::support::catalog::assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
}
