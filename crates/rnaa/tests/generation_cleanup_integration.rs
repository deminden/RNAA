//! Dependency-aware generation retirement through the native CLI.
use crate::support::catalog::generation_entry;
use crate::support::catalog::input_binding;
use crate::support::commands;
use crate::support::project::enable_shared_store;
use crate::support::recovery_fixture as fixture;
use commands::{fails_with_condition, json_output, success};
use fixture::{head, replace};
use rnaa_storage::{error::Condition, generations::OutputGroup};
use std::{fs, path::Path, sync::atomic::Ordering};

fn gc(root: &Path, args: &[&str]) -> serde_json::Value {
    commands::json_output(
        root,
        &[&["storage", "generations", "gc"][..], args].concat(),
    )
}

#[test]
fn preview_keep_trash_restore_and_reuse_preserve_current_native_results() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    enable_shared_store(root);
    success(root, &["quant", "--single-fragment-length", "180"]);
    let old = head(&db, OutputGroup::Quant);
    let seal = fs::read(old.payload_path.parent().unwrap().join("seal.json")).unwrap();
    success(root, &["quant", "--single-fragment-length", "170"]);
    let current = head(&db, OutputGroup::Quant);
    success(
        root,
        &[
            "storage",
            "generations",
            "keep",
            &old.generation_id,
            "--label",
            "paper",
        ],
    );
    assert_eq!(
        generation_entry(&gc(root, &[]), &old)["action"],
        "held_reachable"
    );
    success(
        root,
        &["storage", "generations", "unkeep", &old.generation_id],
    );
    let preview = gc(root, &[]);
    assert!(preview.get("schema_version").is_none());
    assert_eq!(generation_entry(&preview, &old)["action"], "trash");
    assert!(old.payload_path.exists());
    let applied = gc(root, &["--apply"]);
    assert_eq!(generation_entry(&applied, &old)["state"], "TRASHED");
    assert_eq!(head(&db, OutputGroup::Quant), current);
    assert!(db.verify_generation_head(&current).unwrap());
    assert!(!old.payload_path.exists());
    let history = json_output(
        root,
        &commands::quant_lineage_args("RUN1", &["--all-requests", "--verify"]),
    );
    assert!(
        !history["generations"]
            .as_array()
            .unwrap()
            .iter()
            .any(|entry| entry["lineage"]["head"]["generation_id"] == old.generation_id)
    );
    success(
        root,
        &["storage", "generations", "restore", &old.generation_id],
    );
    assert_eq!(
        fs::read(old.payload_path.parent().unwrap().join("seal.json")).unwrap(),
        seal
    );
    assert_eq!(head(&db, OutputGroup::Quant), current);
    success(root, &["quant", "--single-fragment-length", "180"]);
    assert_eq!(head(&db, OutputGroup::Quant), old);
}

#[test]
fn completed_project_purge_authorizes_shared_blob_owner_release_only_after_trash_window() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    enable_shared_store(root);
    success(root, &["quant", "--single-fragment-length", "180"]);
    let old = head(&db, OutputGroup::Quant);
    let old_hash = db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .find(|record| record.kind == rnaa_storage::ArtifactKind::QuantAbundanceH5)
        .unwrap()
        .checksum;
    success(root, &["quant", "--single-fragment-length", "170"]);
    let current = head(&db, OutputGroup::Quant);
    let trashed = gc(root, &["--apply", "--trash-days", "0"]);
    assert_eq!(generation_entry(&trashed, &old)["state"], "TRASHED");
    let before = json_output(root, &["storage", "gc", "--apply"]);
    assert_eq!(
        before["entries"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["sha256"] == old_hash)
            .unwrap()["action"],
        "held_owned"
    );
    let purged = gc(root, &["--apply", "--purge-expired"]);
    assert_eq!(generation_entry(&purged, &old)["state"], "PURGED");
    fails_with_condition(
        root,
        &["storage", "generations", "restore", &old.generation_id],
        Condition::InvalidInput,
    );
    let after = json_output(root, &["storage", "gc", "--apply"]);
    assert_eq!(
        after["entries"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["sha256"] == old_hash)
            .unwrap()["state"],
        "TRASHED"
    );
    assert_eq!(head(&db, OutputGroup::Quant), current);
    assert!(db.verify_generation_head(&current).unwrap());
}

#[test]
fn historical_input_bindings_and_pruning_proofs_survive_retiring_an_unneeded_fit() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "both");
    let unneeded = head(&db, OutputGroup::Quant);
    let current_processing = head(&db, OutputGroup::Preprocess);
    let current_download = head(&db, OutputGroup::Download);
    source.failed.store(true, Ordering::SeqCst);
    success(
        root,
        &[
            "quant",
            "--single-fragment-length",
            "200",
            "--fastq-retention",
            "none",
        ],
    );
    assert_eq!(head(&db, OutputGroup::Quant), original);
    let report = gc(root, &["--apply"]);
    assert_eq!(generation_entry(&report, &unneeded)["state"], "TRASHED");
    assert_eq!(
        generation_entry(&report, &current_processing)["action"],
        "held_reachable"
    );
    assert_eq!(
        generation_entry(&report, &current_download)["action"],
        "held_reachable"
    );
    let binding = input_binding(&db, OutputGroup::Quant, "RUN1");
    db.verify_input_binding(&binding, &rnaa_storage::Fence::never())
        .unwrap();
    assert!(db.verify_generation_head(&original).unwrap());
    let requests = source.request_count();
    success(root, &["quant"]);
    source.assert_requests(requests, &db);
    assert_eq!(head(&db, OutputGroup::Quant), original);
}
