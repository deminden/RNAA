//! Actual native numerical outputs cross the public migration/export boundary.
//! Core fixtures separately test failure, resource and process-death handling.
#![cfg(unix)]
use crate::support;
use rnaa_core::{
    Database, ProjectConfig,
    shared_store::{GcOptions, SharedStore},
    util::compute_sha256,
};
use rusqlite::Connection;
use serde_json::Value;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
};
use support::native::{command, setup, success};

fn science(db: &Database) -> Vec<Value> {
    let conn = Connection::open(db.path()).unwrap();
    conn.prepare("SELECT generation_id,inventory_json,artifacts_json,payload_path FROM artifact_generations WHERE state='COMMITTED' ORDER BY generation_id").unwrap()
        .query_map([],|row| {
            let id:String=row.get(0)?;
            let inventory:String=row.get(1)?;
            let registry:String=row.get(2)?;
            let payload:String=row.get(3)?;
            let seal=fs::read(Path::new(&payload).parent().unwrap().join("seal.json")).unwrap();
            Ok(serde_json::json!({"id":id,"inventory":inventory,"registry":registry,"seal_bytes":seal}))
        }).unwrap().collect::<rusqlite::Result<_>>().unwrap()
}
fn exported(root: &Path) -> BTreeMap<String, String> {
    let out = command(root, &["export", "--what", "all", "--require-current"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let line = stdout
        .lines()
        .find(|l| l.starts_with("export\t"))
        .expect("export must name its published directory");
    let directory = PathBuf::from(line.strip_prefix("export\t").unwrap());
    let manifest: Value =
        serde_json::from_slice(&fs::read(directory.join("export-manifest.json")).unwrap()).unwrap();
    let entries = manifest["files"].as_array().unwrap();
    assert!(!entries.is_empty());
    entries
        .iter()
        .map(|e| {
            let relative = e["output"].as_str().unwrap();
            let path = directory.join(relative);
            let actual = compute_sha256(&path).unwrap();
            assert_eq!(actual, e["output_sha256"].as_str().unwrap());
            (relative.to_owned(), actual)
        })
        .collect()
}

#[test]
fn public_migration_preserves_native_current_and_retained_results_and_strict_exports() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    assert!(config.storage.shared_root.is_empty());
    config.resources.pool_root = root.join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
    for args in [
        vec!["normalize"],
        vec!["deseq2", "--contrast", "condition", "B", "A"],
        vec![
            "corr",
            "--adjust",
            "none",
            "--geneset",
            "topvar:100",
            "--out",
            "dense",
        ],
        vec![
            "corr",
            "--adjust",
            "residualize",
            "--geneset",
            "topvar:100",
            "--out",
            "edges:topk=5",
        ],
    ] {
        success(root, &args);
    }
    let original = science(&db);
    let heads = db.generation_heads().unwrap();
    let exports = exported(root);
    let store = root.join("global");
    let shared = store.to_str().unwrap();
    let args = ["storage", "--shared-root", shared, "migrate-views"];
    let preview = command(root, &args);
    assert!(
        preview.status.success(),
        "{}",
        String::from_utf8_lossy(&preview.stderr)
    );
    let preview: Value = serde_json::from_slice(&preview.stdout).unwrap();
    let planned = preview["entries"].as_array().unwrap();
    let expected: BTreeSet<String> = original
        .iter()
        .flat_map(|generation| {
            serde_json::from_str::<Vec<rnaa_core::ArtifactRecord>>(
                generation["registry"].as_str().unwrap(),
            )
            .unwrap()
        })
        .filter(|record| {
            matches!(
                record.kind,
                rnaa_core::ArtifactKind::FastqR1
                    | rnaa_core::ArtifactKind::FastqR2
                    | rnaa_core::ArtifactKind::FastqSingle
                    | rnaa_core::ArtifactKind::Sra
                    | rnaa_core::ArtifactKind::FastqTrimmedR1
                    | rnaa_core::ArtifactKind::FastqTrimmedR2
                    | rnaa_core::ArtifactKind::FastqTrimmedSingle
                    | rnaa_core::ArtifactKind::ReferenceCdna
                    | rnaa_core::ArtifactKind::ReferenceGtf
                    | rnaa_core::ArtifactKind::ReferenceIndex
                    | rnaa_core::ArtifactKind::ReferenceTx2Gene
                    | rnaa_core::ArtifactKind::ReferenceGeneAnnotation
                    | rnaa_core::ArtifactKind::QuantAbundanceH5
                    | rnaa_core::ArtifactKind::QuantAbundanceTsv
                    | rnaa_core::ArtifactKind::Counts
                    | rnaa_core::ArtifactKind::NormalizedCounts
                    | rnaa_core::ArtifactKind::Vst
                    | rnaa_core::ArtifactKind::VstRds
                    | rnaa_core::ArtifactKind::SizeFactors
                    | rnaa_core::ArtifactKind::DeTable
                    | rnaa_core::ArtifactKind::CorrEdges
                    | rnaa_core::ArtifactKind::CorrDense
                    | rnaa_core::ArtifactKind::CorrModules
                    | rnaa_core::ArtifactKind::EnrichmentTable
                    | rnaa_core::ArtifactKind::AdjustedMatrix
                    | rnaa_core::ArtifactKind::SelectedMatrix
            )
        })
        .map(|record| record.path)
        .collect();
    assert_eq!(
        planned
            .iter()
            .map(|entry| entry["path"].as_str().unwrap().to_owned())
            .collect::<BTreeSet<_>>(),
        expected,
        "input/reference/numerical migration must not absorb supporting sample metadata"
    );
    assert!(planned.iter().any(|e| e["role"] == "COUNTS"));
    assert!(planned.iter().any(|e| e["role"] == "CORR_DENSE"));
    assert!(planned.iter().any(|e| e["role"] == "CORR_EDGES"));
    assert!(!store.exists());
    assert_eq!(science(&db), original);
    let mut args = args.to_vec();
    args.push("--apply");
    let applied = command(root, &args);
    assert!(
        applied.status.success(),
        "{}",
        String::from_utf8_lossy(&applied.stderr)
    );
    let applied: Value = serde_json::from_slice(&applied.stdout).unwrap();
    let entries = applied["entries"].as_array().unwrap();
    assert_eq!(entries.len(), planned.len());
    assert!(entries.iter().all(|e| e["action"] == "migrated"));
    let mut identities = BTreeMap::new();
    for e in entries {
        let path = Path::new(e["path"].as_str().unwrap());
        let shared = Path::new(e["shared_path"].as_str().unwrap());
        let local = path.metadata().unwrap();
        let global = shared.metadata().unwrap();
        assert!(local.permissions().readonly() && global.permissions().readonly());
        assert_eq!((local.nlink(), global.nlink()), (1, 1));
        assert_ne!((local.dev(), local.ino()), (global.dev(), global.ino()));
        assert_eq!(compute_sha256(path).unwrap(), e["sha256"].as_str().unwrap());
        assert_eq!(
            compute_sha256(shared).unwrap(),
            e["sha256"].as_str().unwrap()
        );
        identities.insert(path.to_path_buf(), (local.dev(), local.ino()));
    }
    assert_eq!(science(&db), original);
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(exported(root), exports);
    let repeated = command(root, &args);
    assert!(
        repeated.status.success(),
        "{}",
        String::from_utf8_lossy(&repeated.stderr)
    );
    let repeated: Value = serde_json::from_slice(&repeated.stdout).unwrap();
    assert!(
        repeated["entries"]
            .as_array()
            .unwrap()
            .iter()
            .all(|e| e["action"] == "already_shared")
    );
    for (path, id) in identities {
        let actual = path.metadata().unwrap();
        assert_eq!((actual.dev(), actual.ino()), id);
    }
    let catalog = SharedStore::open(&store).unwrap();
    assert_eq!(
        catalog
            .status()
            .unwrap()
            .iter()
            .map(|b| b.owners)
            .sum::<u64>(),
        entries.len() as u64
    );
    let gc = catalog
        .gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
        .unwrap();
    assert!(gc.errors.is_empty(), "{:?}", gc.errors);
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    assert_eq!(science(&db), original);
    assert_eq!(db.generation_heads().unwrap(), heads);
}
