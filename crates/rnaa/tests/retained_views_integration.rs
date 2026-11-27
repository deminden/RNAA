//! Actual native numerical outputs cross the public migration/export boundary.
//! Core fixtures separately test failure, resource and process-death handling.
#![cfg(unix)]
use crate::support;
use crate::support::catalog::{committed_science, shared_owner_count};
use crate::support::commands::{corr_unadjusted, printed_directory};
use crate::support::project::save_config;
use crate::support::shared_analysis::{assert_shared_file, collect_shared_blobs, migrate_views};
use rnaa_storage::{ProjectConfig, shared_store::SharedStore, util::compute_sha256};
use serde_json::Value;
use std::{
    collections::{BTreeMap, BTreeSet},
    os::unix::fs::MetadataExt,
    path::Path,
};
use support::native::success;

fn exported(root: &Path) -> BTreeMap<String, String> {
    let directory = printed_directory(
        root,
        &["export", "--what", "all", "--require-current"],
        "export",
    );
    let manifest: Value = crate::support::tables::read_json(directory.join("export-manifest.json"));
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
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    assert!(config.storage.shared_root.is_empty());
    config.resources.pool_root = root.join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    save_config(&paths, &db, &config);
    for args in [
        vec!["normalize"],
        vec!["deseq2", "--contrast", "condition", "B", "A"],
        corr_unadjusted("topvar:100", "dense").to_vec(),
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
    support::native::configure_current_correlation(&paths, &db);
    let original = committed_science(&db);
    let exports = exported(root);
    let store = root.join("global");
    let preview = migrate_views(root, &store, &[], false);
    let planned = preview["entries"].as_array().unwrap();
    let expected: BTreeSet<String> = original
        .generations
        .iter()
        .flat_map(|generation| {
            serde_json::from_str::<Vec<rnaa_storage::ArtifactRecord>>(&generation.registry).unwrap()
        })
        .filter(|record| {
            matches!(
                record.kind,
                rnaa_storage::ArtifactKind::FastqR1
                    | rnaa_storage::ArtifactKind::FastqR2
                    | rnaa_storage::ArtifactKind::FastqSingle
                    | rnaa_storage::ArtifactKind::Sra
                    | rnaa_storage::ArtifactKind::FastqTrimmedR1
                    | rnaa_storage::ArtifactKind::FastqTrimmedR2
                    | rnaa_storage::ArtifactKind::FastqTrimmedSingle
                    | rnaa_storage::ArtifactKind::ReferenceCdna
                    | rnaa_storage::ArtifactKind::ReferenceGtf
                    | rnaa_storage::ArtifactKind::ReferenceIndex
                    | rnaa_storage::ArtifactKind::ReferenceTx2Gene
                    | rnaa_storage::ArtifactKind::ReferenceGeneAnnotation
                    | rnaa_storage::ArtifactKind::QuantAbundanceH5
                    | rnaa_storage::ArtifactKind::Counts
                    | rnaa_storage::ArtifactKind::NormalizedCounts
                    | rnaa_storage::ArtifactKind::Vst
                    | rnaa_storage::ArtifactKind::SizeFactors
                    | rnaa_storage::ArtifactKind::DeTable
                    | rnaa_storage::ArtifactKind::CorrEdges
                    | rnaa_storage::ArtifactKind::CorrDense
                    | rnaa_storage::ArtifactKind::CorrModules
                    | rnaa_storage::ArtifactKind::EnrichmentTable
                    | rnaa_storage::ArtifactKind::AdjustedMatrix
                    | rnaa_storage::ArtifactKind::SelectedMatrix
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
    assert_eq!(committed_science(&db), original);
    let applied = migrate_views(root, &store, &[], true);
    let entries = applied["entries"].as_array().unwrap();
    assert_eq!(entries.len(), planned.len());
    assert!(entries.iter().all(|e| e["action"] == "migrated"));
    let mut identities = BTreeMap::new();
    for e in entries {
        let path = Path::new(e["path"].as_str().unwrap());
        let shared = Path::new(e["shared_path"].as_str().unwrap());
        assert_shared_file(path, shared, e["sha256"].as_str().unwrap());
        let local = path.metadata().unwrap();
        identities.insert(path.to_path_buf(), (local.dev(), local.ino()));
    }
    assert_eq!(committed_science(&db), original);
    assert_eq!(exported(root), exports);
    let repeated = migrate_views(root, &store, &[], true);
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
    assert_eq!(shared_owner_count(&catalog), entries.len() as u64);
    let gc = collect_shared_blobs(&catalog);
    assert!(gc.errors.is_empty(), "{:?}", gc.errors);
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    assert_eq!(committed_science(&db), original);
}
