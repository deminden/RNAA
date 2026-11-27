use super::{assert_owned_blobs_survive, support::*};
use rnaa_storage::generations::GenerationGcOptions;

#[test]
fn retired_correlation_views_retain_owners_until_verified_purge() -> Result<()> {
    let (root, db) = temporary_project()?;
    let old = publish(&db, OutputGroup::Corr)?;
    let current = publish(&db, OutputGroup::Corr)?;
    verify_retained_history(&db, root.path(), old, current, &[2])
}

pub(super) fn verify_retained_history(
    db: &Database,
    root: &Path,
    old: GenerationHead,
    current: GenerationHead,
    owners_per_blob_per_generation: &[u64],
) -> Result<()> {
    let original = frozen(db)?;
    let shared_root = root.join("global");
    drop(migrate(db, &shared_root, &[], true)?);
    let receipts = associations(db)?;
    let store = SharedStore::open(&shared_root)?;
    let owners =
        || -> Result<Vec<u64>> { Ok(store.status()?.iter().map(|blob| blob.owners).collect()) };
    let doubled: Vec<_> = owners_per_blob_per_generation
        .iter()
        .map(|owners| 2 * owners)
        .collect();
    assert_eq!(owners()?, doubled);
    let options = GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 0,
    };
    let retired = db.generation_gc(options)?;
    assert!(
        !retired.busy && retired.errors.is_empty(),
        "{:?}",
        retired.errors
    );
    assert!(
        retired
            .entries
            .iter()
            .any(|e| e.generation_id == old.generation_id && e.state == "TRASHED")
    );
    assert!(db.verify_generation_head(&current)?);
    let skipped = migrate(
        db,
        &shared_root,
        std::slice::from_ref(&old.generation_id),
        false,
    )?;
    assert!(skipped.report().entries.is_empty());
    assert!(skipped.report().skipped_generations[&old.generation_id].contains("restore retired"));
    drop(skipped);
    assert_owned_blobs_survive(&store, PURGE_BLOBS)?;
    assert_eq!(owners()?, doubled);
    db.generation_restore(&old.generation_id)?;
    assert!(db.verify_generation_head(&old)?);
    assert_eq!(frozen(db)?, original);
    assert_eq!(associations(db)?, receipts);
    assert!(db.verify_generation_head(&current)?);
    assert_eq!(
        db.generation_head(current.output_group, &current.subject)?,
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
    let skipped = migrate(
        db,
        &shared_root,
        std::slice::from_ref(&old.generation_id),
        false,
    )?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(
        skipped.report().skipped_generations[&old.generation_id],
        "generation payload was permanently purged; it cannot be restored or migrated"
    );
    assert_eq!(associations(db)?, receipts);
    drop(skipped);
    let gc = store.gc(PURGE_BLOBS)?;
    assert!(gc.errors.is_empty(), "{:?}", gc.errors);
    assert_eq!(owners()?, owners_per_blob_per_generation);
    assert!(db.verify_generation_head(&current)?);
    assert_eq!(associations(db)?, receipts);
    Ok(())
}
