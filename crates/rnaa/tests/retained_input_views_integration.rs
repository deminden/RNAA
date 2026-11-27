//! Native trimming/counts from a deterministic HTTP FASTQ source. Core ownership
//! fixtures cover archive/extracted roles; real SRA decoding is qualified separately.
#![cfg(unix)]
use crate::support::catalog::{committed_science, event_count, shared_owner_count};
use crate::support::commands;
use crate::support::recovery_fixture as fixture;
use crate::support::shared_analysis::{assert_shared_file, collect_shared_blobs, migrate_views};
use commands::{json_output, success, trash_inputs_now};
use fixture::head;
use rnaa_storage::{generations::OutputGroup, shared_store::SharedStore};
use std::{fs, path::Path};

#[test]
fn migrated_raw_and_trimmed_views_preserve_native_counts_reuse_and_file_retention() {
    let (temp, source, _, db) = fixture::remote_project("both");
    let root = temp.path();
    let raw = head(&db, OutputGroup::Download);
    let trimmed = head(&db, OutputGroup::Preprocess);
    let counts = head(&db, OutputGroup::Quant);
    let original = committed_science(&db);
    let fits = || event_count(&db, "quant", "quantification started");
    let computations = fits();
    assert_eq!(computations, 1);
    let gets = || source.get_count();
    let downloads = gets();
    let store_root = root.join("global");
    let migrate = |apply| migrate_views(root, &store_root, &[&raw, &trimmed], apply);
    let preview = migrate(false);
    assert_eq!(preview["entries"].as_array().unwrap().len(), 2);
    assert!(!store_root.exists());
    assert_eq!(committed_science(&db), original);
    let applied = migrate(true);
    let entries = applied["entries"].as_array().unwrap();
    assert_eq!(entries.len(), 2);
    for entry in entries {
        assert!(matches!(
            entry["role"].as_str(),
            Some("FASTQ_SINGLE" | "FASTQ_TRIMMED_SINGLE")
        ));
        let local = Path::new(entry["path"].as_str().unwrap());
        let global = Path::new(entry["shared_path"].as_str().unwrap());
        assert_shared_file(local, global, entry["sha256"].as_str().unwrap());
    }
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert_eq!(fits(), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(committed_science(&db), original);
    let store = SharedStore::open(&store_root).unwrap();
    let owners = || shared_owner_count(&store);
    assert_eq!(owners(), 2);
    let trashed = trash_inputs_now(root, "fastq");
    assert!(trashed["errors"].as_array().unwrap().is_empty());
    let trash_id = trashed["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|e| e["trash_id"].as_str())
        .unwrap();
    collect_shared_blobs(&store);
    assert_eq!(owners(), 2);
    json_output(root, &["storage", "files", "restore", trash_id]);
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(fits(), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(committed_science(&db), original);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    trash_inputs_now(root, "fastq");
    crate::support::commands::purge_expired_files(root, 2);
    let collected = collect_shared_blobs(&store);
    assert!(collected.errors.is_empty());
    assert_eq!(owners(), 0);
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(fits(), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(committed_science(&db), original);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert!(db.verify_generation_head(&raw).unwrap());
    assert!(db.verify_generation_head(&trimmed).unwrap());
    let skipped = migrate(true);
    assert!(skipped["entries"].as_array().unwrap().is_empty());
    assert_eq!(skipped["skipped_files"].as_object().unwrap().len(), 2);
    assert!(
        !entries
            .iter()
            .any(|e| fs::exists(e["path"].as_str().unwrap()).unwrap())
    );
}
