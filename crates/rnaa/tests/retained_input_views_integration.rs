//! Native trimming/counts from a deterministic HTTP FASTQ source. Core ownership
//! fixtures cover archive/extracted roles; real SRA decoding is qualified separately.
#![cfg(unix)]
#[path = "support/commands.rs"]
mod commands;
#[path = "support/recovery_fixture.rs"]
mod fixture;
use commands::{command, success};
use fixture::{Source, head, setup};
use rnaa_core::{
    Database,
    generations::OutputGroup,
    shared_store::{GcOptions, SharedStore},
    util::compute_sha256,
};
use rusqlite::{Connection, OpenFlags};
use serde_json::Value;
use std::{fs, os::unix::fs::MetadataExt, path::Path};

fn science(db: &Database) -> Value {
    let conn = Connection::open_with_flags(db.path(), OpenFlags::SQLITE_OPEN_READ_ONLY).unwrap();
    let generations=conn.prepare("SELECT generation_id,inventory_json,artifacts_json,payload_path FROM artifact_generations WHERE state='COMMITTED' ORDER BY generation_id").unwrap()
        .query_map([],|r|Ok((r.get::<_,String>(0)?,r.get::<_,String>(1)?,r.get::<_,String>(2)?,r.get::<_,String>(3)?))).unwrap()
        .map(|r| {let (id,inventory,registry,payload)=r.unwrap();serde_json::json!([id,inventory,registry,compute_sha256(&Path::new(&payload).parent().unwrap().join("seal.json")).unwrap()])}).collect::<Vec<_>>();
    let requests = conn
        .prepare(
            "SELECT request_sha256,request_json FROM scientific_requests ORDER BY request_sha256",
        )
        .unwrap()
        .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?)))
        .unwrap()
        .collect::<rusqlite::Result<Vec<_>>>()
        .unwrap();
    serde_json::json!({"generations":generations,"requests":requests})
}
fn json(root: &Path, args: &[&str]) -> Value {
    let result = command(root, args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    serde_json::from_slice(&result.stdout).unwrap()
}
fn fits(db: &Database) -> usize {
    db.list_events(1000)
        .unwrap()
        .iter()
        .filter(|e| e.message == "quantification started")
        .count()
}

#[test]
fn migrated_raw_and_trimmed_views_preserve_native_counts_reuse_and_file_retention() {
    let source = Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (_, db) = setup(root, Some(&source), "both");
    let raw = head(&db, OutputGroup::Download);
    let trimmed = head(&db, OutputGroup::Preprocess);
    let counts = head(&db, OutputGroup::Quant);
    let heads = db.generation_heads().unwrap();
    let original = science(&db);
    let computations = fits(&db);
    assert_eq!(computations, 1);
    let gets = || {
        source
            .request_lines
            .lock()
            .unwrap()
            .iter()
            .filter(|r| r.starts_with("GET "))
            .count()
    };
    let downloads = gets();
    let store_root = root.join("global");
    let arguments = [
        "storage",
        "--shared-root",
        store_root.to_str().unwrap(),
        "migrate-views",
        "--generation",
        raw.generation_id.as_str(),
        "--generation",
        trimmed.generation_id.as_str(),
    ];
    let preview = json(root, &arguments);
    assert_eq!(preview["entries"].as_array().unwrap().len(), 2);
    assert!(!store_root.exists());
    assert_eq!(science(&db), original);
    let mut applied_args = arguments.to_vec();
    applied_args.push("--apply");
    let applied = json(root, &applied_args);
    let entries = applied["entries"].as_array().unwrap();
    assert_eq!(entries.len(), 2);
    for entry in entries {
        assert!(matches!(
            entry["role"].as_str(),
            Some("FASTQ_SINGLE" | "FASTQ_TRIMMED_SINGLE")
        ));
        let local = Path::new(entry["path"].as_str().unwrap());
        let global = Path::new(entry["shared_path"].as_str().unwrap());
        let a = local.metadata().unwrap();
        let b = global.metadata().unwrap();
        assert!(a.permissions().readonly() && b.permissions().readonly());
        assert_eq!((a.nlink(), b.nlink()), (1, 1));
        assert_ne!((a.dev(), a.ino()), (b.dev(), b.ino()));
        assert_eq!(
            compute_sha256(local).unwrap(),
            compute_sha256(global).unwrap()
        );
    }
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert_eq!(fits(&db), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(science(&db), original);
    assert_eq!(db.generation_heads().unwrap(), heads);
    let store = SharedStore::open(&store_root).unwrap();
    let owners = || {
        store
            .status()
            .unwrap()
            .iter()
            .map(|b| b.owners)
            .sum::<u64>()
    };
    assert_eq!(owners(), 2);
    let trashed = json(
        root,
        &[
            "storage",
            "files",
            "clean",
            "--mode",
            "fastq",
            "--apply",
            "--trash-days",
            "0",
        ],
    );
    assert!(trashed["errors"].as_array().unwrap().is_empty());
    let trash_id = trashed["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|e| e["trash_id"].as_str())
        .unwrap();
    store
        .gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
        .unwrap();
    assert_eq!(owners(), 2);
    json(root, &["storage", "files", "restore", trash_id]);
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(fits(&db), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(science(&db), original);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    json(
        root,
        &[
            "storage",
            "files",
            "clean",
            "--mode",
            "fastq",
            "--apply",
            "--trash-days",
            "0",
        ],
    );
    let purged = json(
        root,
        &["storage", "files", "gc", "--apply", "--purge-expired"],
    );
    assert!(purged["errors"].as_array().unwrap().is_empty());
    assert_eq!(
        purged["entries"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|e| e["state"] == "PURGED")
            .count(),
        2
    );
    let collected = store
        .gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
        .unwrap();
    assert!(collected.errors.is_empty());
    assert_eq!(owners(), 0);
    success(root, &["quant", "--fastq-retention", "both"]);
    assert_eq!(fits(&db), computations);
    assert_eq!(gets(), downloads);
    assert_eq!(science(&db), original);
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert!(db.verify_generation_head(&counts).unwrap());
    assert!(db.verify_generation_head(&raw).unwrap());
    assert!(db.verify_generation_head(&trimmed).unwrap());
    let skipped = json(root, &applied_args);
    assert!(skipped["entries"].as_array().unwrap().is_empty());
    assert_eq!(skipped["skipped_files"].as_object().unwrap().len(), 2);
    assert!(
        !entries
            .iter()
            .any(|e| fs::exists(e["path"].as_str().unwrap()).unwrap())
    );
}
