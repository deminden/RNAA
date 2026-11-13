use super::support::*;
use rnaa_core::{LibraryLayout, RunRecord};
use std::collections::BTreeMap;

#[test]
fn preview_apply_and_idempotence_preserve_current_and_retained_sealed_history() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    db.upsert_run(&RunRecord {
        project_id: db.project_id().into(),
        study_accession: "study".into(),
        source_study_accession: None,
        run_accession: "RUN".into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: LibraryLayout::Single,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: BTreeMap::new(),
        state: RunState::Verified,
        last_error: None,
        updated_at: now_rfc3339(),
    })?;
    let mut histories = Vec::new();
    for group in [OutputGroup::Quant, OutputGroup::De, OutputGroup::Corr] {
        histories.push(publish(&db, group)?);
        histories.push(publish(&db, group)?);
    }
    let original = frozen(&db)?;
    let heads = db.generation_heads()?;
    let config = ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    let store = root.path().join("global");
    let preview = db.migrate_retained_views(&store, &[], false, &config, &|| Ok(()))?;
    assert!(!preview.report().busy);
    assert_eq!(preview.report().entries.len(), 12);
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    assert_eq!(frozen(&db)?, original);
    drop(preview);
    let applied = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert!(!applied.report().busy);
    assert_eq!(applied.report().entries.len(), 12);
    assert!(
        applied
            .report()
            .entries
            .iter()
            .all(|e| e.action == "migrated" && e.method.is_some())
    );
    assert_eq!(db.generation_heads()?, heads);
    assert_eq!(frozen(&db)?, original);
    let mut identities = BTreeMap::new();
    for entry in &applied.report().entries {
        let path = PathBuf::from(&entry.path);
        let meta = path.symlink_metadata()?;
        assert!(meta.permissions().readonly());
        assert_eq!(meta.nlink(), 1);
        let blob = store
            .join("blobs/sha256")
            .join(&entry.sha256[..2])
            .join(&entry.sha256[2..4])
            .join(&entry.sha256);
        let global = blob.metadata()?;
        assert!(global.permissions().readonly());
        assert_eq!(global.nlink(), 1);
        assert_ne!((meta.dev(), meta.ino()), (global.dev(), global.ino()));
        assert_eq!(fs::read(&path)?, fs::read(&blob)?);
        if path.file_name().unwrap() == "private.tsv" {
            assert_eq!(
                meta.permissions().mode() & 0o777,
                0o400,
                "migration widened private view access"
            );
            assert_eq!(
                global.permissions().mode() & 0o777,
                0o400,
                "migration widened private blob access"
            );
        }
        identities.insert(entry.path.clone(), (meta.dev(), meta.ino()));
    }
    drop(applied);
    for head in &histories {
        assert!(db.verify_generation_head(head)?);
        if head.output_group == OutputGroup::Corr {
            for directory in ["metadata", "metadata_source"] {
                let path = head.payload_path.join(directory).join("samplesheet.tsv");
                assert!(!path.metadata()?.permissions().readonly());
                assert!(!associations(&db)?.iter().any(|r| Path::new(&r.1) == path));
            }
        }
    }
    let catalog = SharedStore::open(&store)?;
    let status = catalog.status()?;
    assert_eq!(status.len(), 2);
    assert_eq!(status.iter().map(|b| b.owners).sum::<u64>(), 12);
    assert!(status.iter().all(|b| b.prepared_owners == 0));
    let gc = catalog.gc(GcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    })?;
    assert!(gc.errors.is_empty(), "{:?}", gc.errors);
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    let receipts = associations(&db)?;
    let repeated = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert_eq!(repeated.report().entries.len(), 12);
    assert!(
        repeated
            .report()
            .entries
            .iter()
            .all(|e| e.action == "already_shared")
    );
    assert_eq!(associations(&db)?, receipts);
    assert_eq!(frozen(&db)?, original);
    assert_eq!(db.generation_heads()?, heads);
    for (path, id) in identities {
        let meta = fs::metadata(path)?;
        assert_eq!((meta.dev(), meta.ino()), id);
    }
    let aux = receipts
        .iter()
        .filter(|r| r.1.ends_with("selected_matrix.h5"))
        .collect::<Vec<_>>();
    assert_eq!(aux.len(), 2);
    assert!(aux.iter().all(
        |r| serde_json::from_str::<serde_json::Value>(&r.2).unwrap()["role"] == "SEALED_AUXILIARY"
    ));
    assert!(
        db.list_artifacts()?
            .iter()
            .filter(|r| r.kind != ArtifactKind::Manifest)
            .all(|r| r.blob_id.is_some())
    );
    assert!(
        !db.list_artifacts()?
            .iter()
            .any(|r| r.kind == ArtifactKind::SealedAuxiliary)
    );
    Ok(())
}

#[test]
fn a_public_existing_blob_cannot_widen_a_private_retained_view() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db, OutputGroup::De)?;
    let private = head.payload_path.join("de/private.tsv");
    let hash = rnaa_core::util::compute_sha256(&private)?;
    let store = root.path().join("global");
    SharedStore::open(&store)?;
    let blob = store
        .join("blobs/sha256")
        .join(&hash[..2])
        .join(&hash[2..4])
        .join(&hash);
    fs::create_dir_all(blob.parent().unwrap())?;
    fs::write(&blob, PRIVATE)?;
    fs::set_permissions(&blob, fs::Permissions::from_mode(0o444))?;
    let config = ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    let migrated = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert_eq!(migrated.report().entries.len(), 3);
    assert_eq!(
        fs::metadata(&private)?.permissions().mode() & 0o777,
        0o400,
        "a shared blob's policy must not broaden the existing project file"
    );
    assert_eq!(fs::metadata(&blob)?.permissions().mode() & 0o777, 0o444);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}
