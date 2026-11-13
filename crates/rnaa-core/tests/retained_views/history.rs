use super::support::*;
use rnaa_core::generations::GenerationGcOptions;
use rnaa_core::shared_store::LegacyImportOptions;

#[test]
fn retired_migrated_generations_retain_owners_until_verified_purge() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let old = publish(&db, OutputGroup::Corr)?;
    let current = publish(&db, OutputGroup::Corr)?;
    let original = frozen(&db)?;
    let config = resources(root.path());
    let shared_root = root.path().join("global");
    drop(db.migrate_retained_views(&shared_root, &[], true, &config, &|| Ok(()))?);
    let receipts = associations(&db)?;
    let store = SharedStore::open(&shared_root)?;
    assert_eq!(store.status()?[0].owners, 4);
    let options = GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 0,
    };
    let retired = db.generation_gc(options)?;
    assert!(!retired.busy && retired.errors.is_empty());
    assert!(
        retired
            .entries
            .iter()
            .any(|e| e.generation_id == old.generation_id && e.state == "TRASHED")
    );
    assert!(db.verify_generation_head(&current)?);
    let skipped = db.migrate_retained_views(
        &shared_root,
        std::slice::from_ref(&old.generation_id),
        false,
        &config,
        &|| Ok(()),
    )?;
    assert!(skipped.report().entries.is_empty());
    assert!(skipped.report().skipped_generations[&old.generation_id].contains("restore retired"));
    drop(skipped);
    assert!(
        store
            .gc(GcOptions {
                apply: true,
                purge_expired: true,
                trash_days: 0
            })?
            .entries
            .iter()
            .all(|e| e.action == "held_owned")
    );
    assert_eq!(store.status()?[0].owners, 4);
    db.generation_restore(&old.generation_id)?;
    assert!(db.verify_generation_head(&old)?);
    assert_eq!(frozen(&db)?, original);
    assert_eq!(associations(&db)?, receipts);
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())?,
        Some(current.clone())
    );
    let report = db.generation_gc(options)?;
    assert!(!report.busy && report.errors.is_empty());
    let purged = db.generation_gc(GenerationGcOptions {
        purge_expired: true,
        ..options
    })?;
    assert!(!purged.busy && purged.errors.is_empty());
    assert!(
        purged
            .entries
            .iter()
            .any(|e| e.generation_id == old.generation_id && e.state == "PURGED")
    );
    let skipped = db.migrate_retained_views(
        &shared_root,
        std::slice::from_ref(&old.generation_id),
        false,
        &config,
        &|| Ok(()),
    )?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(
        skipped.report().skipped_generations[&old.generation_id],
        "generation payload was permanently purged; it cannot be restored or migrated"
    );
    assert_eq!(associations(&db)?, receipts);
    drop(skipped);
    let gc = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.errors.is_empty(), "{:?}", gc.errors);
    assert_eq!(store.status()?[0].owners, 2);
    assert!(db.verify_generation_head(&current)?);
    assert_eq!(associations(&db)?, receipts);
    Ok(())
}

#[test]
fn legacy_owner_inventory_includes_sealed_auxiliary_views_without_promoting_scientific_roles()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let old = publish(&db, OutputGroup::Corr)?;
    let current = publish(&db, OutputGroup::Corr)?;
    let original = frozen(&db)?;
    let config = resources(root.path());
    let shared_root = root.path().join("global");
    drop(db.migrate_retained_views(&shared_root, &[], true, &config, &|| Ok(()))?);
    let conn = Connection::open(shared_root.join("catalog.sqlite3"))?;
    conn.execute("DELETE FROM owners", [])?;
    conn.execute("UPDATE blobs SET legacy_hold=1", [])?;
    let store = SharedStore::open(&shared_root)?;
    let imported = store.import_legacy(
        &[root.path().to_path_buf()],
        LegacyImportOptions {
            apply: true,
            complete_project_inventory: true,
        },
    )?;
    assert!(imported.errors.is_empty(), "{:?}", imported.errors);
    assert!(imported.busy_projects.is_empty());
    assert!(imported.complete);
    let status = store.status()?;
    assert_eq!(status[0].owners, 4);
    assert!(!status[0].legacy_hold);
    assert!(db.verify_generation_head(&old)? && db.verify_generation_head(&current)?);
    assert_eq!(frozen(&db)?, original);
    assert!(
        !db.list_artifacts()?
            .iter()
            .any(|r| r.kind == ArtifactKind::SealedAuxiliary)
    );
    Ok(())
}
