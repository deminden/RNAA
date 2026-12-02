use super::{assert_owned_blobs_survive, support::*, verified_views, verify_reused_views};
use rnaa_storage::{LibraryLayout, RunRecord};
use std::collections::BTreeMap;

#[test]
fn preview_apply_and_idempotence_preserve_current_and_retained_sealed_history() -> Result<()> {
    let (root, db) = temporary_project()?;
    db.upsert_run(&RunRecord::new(
        db.project_id(),
        "study",
        "RUN",
        LibraryLayout::Single,
        RunState::Verified,
    ))?;
    let mut histories = Vec::new();
    for group in [OutputGroup::Quant, OutputGroup::De, OutputGroup::Corr] {
        histories.push(publish(&db, group)?);
        histories.push(publish(&db, group)?);
    }
    let mut metadata_identities = BTreeMap::new();
    for head in histories
        .iter()
        .filter(|head| head.output_group == OutputGroup::Corr)
    {
        for directory in ["metadata", "metadata_source"] {
            let path = head.payload_path.join(directory).join("samplesheet.tsv");
            let metadata = path.metadata()?;
            metadata_identities.insert(path, (metadata.dev(), metadata.ino()));
        }
    }
    let original = frozen(&db)?;
    let heads = db.generation_heads()?;
    let store = root.path().join("global");
    let preview = migrate(&db, &store, &[], false)?;
    assert!(!preview.report().busy);
    assert_eq!(preview.report().entries.len(), 12);
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    assert_eq!(frozen(&db)?, original);
    drop(preview);
    let applied = migrate(&db, &store, &[], true)?;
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
    let identities = verified_views(applied.report())?;
    let canonical_store = store.canonicalize()?;
    for entry in &applied.report().entries {
        let path = Path::new(&entry.path);
        let blob = blob_path(&canonical_store, &entry.sha256);
        assert_eq!(entry.shared_path, blob);
        if path.file_name().unwrap() == "private.tsv" {
            assert_eq!(
                path.symlink_metadata()?.permissions().mode() & 0o777,
                0o400,
                "migration widened private view access"
            );
            assert_eq!(
                blob.symlink_metadata()?.permissions().mode() & 0o777,
                0o400,
                "migration widened private blob access"
            );
        }
    }
    drop(applied);
    for head in &histories {
        assert!(db.verify_generation_head(head)?);
    }
    let receipts = associations(&db)?;
    for (path, identity) in metadata_identities {
        let metadata = path.metadata()?;
        assert!(metadata.permissions().readonly());
        assert_eq!((metadata.dev(), metadata.ino()), identity);
        assert!(!receipts.iter().any(|r| Path::new(&r.1) == path));
    }
    let catalog = SharedStore::open(&store)?;
    let status = catalog.status()?;
    assert_eq!(status.len(), 2);
    assert_eq!(status.iter().map(|b| b.owners).sum::<u64>(), 12);
    assert!(status.iter().all(|b| b.prepared_owners == 0));
    assert_owned_blobs_survive(
        &catalog,
        GcOptions {
            apply: true,
            purge_expired: false,
            trash_days: 7,
        },
    )?;
    let receipts = associations(&db)?;
    let repeated = migrate(&db, &store, &[], true)?;
    verify_reused_views(repeated.report(), identities)?;
    assert_eq!(associations(&db)?, receipts);
    assert_eq!(frozen(&db)?, original);
    assert_eq!(db.generation_heads()?, heads);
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
    let (root, db) = temporary_project()?;
    let head = publish(&db, OutputGroup::De)?;
    let private = head.payload_path.join("de/private.tsv");
    let hash = rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&private)?;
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
    let migrated = db.migrate_retained_views(&store, &[], true, &config, &Fence::never())?;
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
