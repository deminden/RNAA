use super::*;

fn clean_pair(db: &Database, purge_expired: bool) -> Result<FileCleanupReport> {
    let report = cleanup_when_idle(
        db,
        FileCleanupOptions {
            purge_expired,
            trash_days: 0,
            ..options(true)
        },
    )?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    let state = if purge_expired { "PURGED" } else { "TRASHED" };
    assert_eq!(
        report
            .entries
            .iter()
            .filter(|entry| entry.state == state)
            .count(),
        2
    );
    Ok(report)
}

fn migrate_inputs(
    db: &Database,
    store_root: &Path,
    generation: &GenerationHead,
) -> Result<crate::generations::AdmittedViewMigration> {
    let resources = crate::resources::ResourceConfig {
        pool_root: store_root.with_file_name("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    crate::test_support::retry_while_busy(
        || {
            db.migrate_retained_views(
                store_root,
                std::slice::from_ref(&generation.generation_id),
                true,
                &resources,
                &crate::Fence::never(),
            )
        },
        |migration| migration.report().busy,
    )
}

#[test]
fn retained_view_retries_the_same_intent_after_a_failed_association_commit() -> Result<()> {
    let (root, db, producer, _) = setup()?;
    let store_root = root.path().join("global");
    let migrate = || migrate_inputs(&db, &store_root, &producer);
    db.write(|conn| {
        conn.execute_batch(
            "CREATE TRIGGER reject_view_commit BEFORE UPDATE OF state ON generation_shared_views
             WHEN NEW.state='COMMITTED'
             BEGIN SELECT RAISE(ABORT, 'test rejected view commit'); END;",
        )?;
        Ok(())
    })?;
    let error = migrate()
        .err()
        .context("expected association commit to fail")?;
    assert!(
        matches!(error.downcast_ref::<rusqlite::Error>(),
            Some(rusqlite::Error::SqliteFailure(failure, _))
                if failure.extended_code.get() == rusqlite::ffi::SQLITE_CONSTRAINT_TRIGGER),
        "{error:#}"
    );
    let (path, digest): (String, String) = db.read(|conn| {
        Ok(conn.query_row(
            "SELECT artifact_path,descriptor_sha256 FROM generation_shared_views
             WHERE state='PREPARED' AND method IS NULL AND view_identity_json IS NULL",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )?)
    })?;
    db.write(|conn| {
        conn.execute_batch("DROP TRIGGER reject_view_commit")?;
        Ok(())
    })?;
    assert_eq!(migrate()?.report().entries.len(), 2);
    let committed_digest: String = db.read(|conn| {
        Ok(conn.query_row(
            "SELECT descriptor_sha256 FROM generation_shared_views
             WHERE artifact_path=?1 AND state='COMMITTED'",
            [&path],
            |row| row.get(0),
        )?)
    })?;
    assert_eq!(digest, committed_digest);
    assert!(
        migrate()?
            .report()
            .entries
            .iter()
            .all(|entry| entry.action == "already_shared")
    );
    Ok(())
}

#[test]
fn migrated_input_views_keep_owners_until_verified_file_purge() -> Result<()> {
    use crate::shared_store::{GcOptions, SharedStore};
    let (root, db, producer, counts) = setup()?;
    let store_root = root.path().join("global");
    let migrate = || migrate_inputs(&db, &store_root, &producer);
    let original = db.generation_output_artifacts(&producer)?;
    let original_data = original
        .iter()
        .map(|f| Ok((f.path.clone(), fs::read(&f.path)?)))
        .collect::<Result<Vec<_>>>()?;
    let migrated = migrate()?;
    assert_eq!(migrated.report().entries.len(), 2);
    drop(migrated);
    let store = SharedStore::open(&store_root)?;
    let collect = || {
        store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
    };
    let owners =
        || Ok::<_, anyhow::Error>(store.status()?.iter().map(|blob| blob.owners).sum::<u64>());
    let assert_held_owned = || -> Result<()> {
        assert!(
            collect()?
                .entries
                .iter()
                .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
        );
        assert_eq!(owners()?, 2);
        Ok(())
    };
    let assert_migration_skips = |reason: &str| -> Result<()> {
        let skipped = migrate()?;
        let report = skipped.report();
        assert!(report.entries.is_empty());
        assert_eq!(report.skipped_files.len(), 2);
        assert!(
            report
                .skipped_files
                .values()
                .all(|value| value.contains(reason))
        );
        Ok(())
    };
    let assert_owned = || -> Result<()> {
        assert!(collect()?.errors.is_empty());
        assert_eq!(owners()?, 2);
        Ok(())
    };
    assert_eq!(owners()?, 2);
    let trashed = clean_pair(&db, false)?;
    assert_owned()?;
    assert_migration_skips("restore")?;
    let id = trashed
        .entries
        .iter()
        .find_map(|entry| entry.trash_id.as_deref())
        .unwrap();
    db.restore_file_trash(id)?;
    assert!(db.verify_generation_head(&producer)?);
    assert!(db.verify_generation_head(&counts)?);
    assert_eq!(db.generation_output_artifacts(&producer)?, original);
    assert_owned()?;
    clean_pair(&db, false)?;
    clean_pair(&db, true)?;
    assert_migration_skips("permanently purged")?;
    let rows = db.file_trash_rows(ReceiptScope::All)?;
    let witnesses = rows
        .iter()
        .filter(|row| row.state == "PURGED")
        .map(|row| {
            let path = db.file_receipt_path(&row.descriptor.trash_id, false)?;
            Ok((path.clone(), fs::read(path)?))
        })
        .collect::<Result<Vec<_>>>()?;
    for (path, _) in &witnesses {
        fs::write(path, b"{}")?;
    }
    assert_held_owned()?;
    for (path, bytes) in &witnesses {
        fs::write(path, bytes)?;
    }
    // Byte-identical unowned replacement is not a new view incarnation.
    for (path, bytes) in &original_data {
        fs::write(path, bytes)?;
    }
    let skipped = migrate()?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(skipped.report().skipped_files.len(), 2);
    drop(skipped);
    assert_held_owned()?;
    for file in &original {
        fs::remove_file(&file.path)?;
    }
    let payload = producer.payload_path.clone();
    let saved = payload.with_file_name("saved-payload");
    let foreign = root.path().join("foreign-empty");
    fs::create_dir(&foreign)?;
    fs::rename(&payload, &saved)?;
    std::os::unix::fs::symlink(&foreign, &payload)?;
    assert_held_owned()?;
    fs::remove_file(&payload)?;
    fs::rename(saved, &payload)?;
    assert!(foreign.is_dir());
    let maintenance = super::super::super::pins::maintenance_lock(&db)?.unwrap();
    assert_held_owned()?;
    drop(maintenance);
    assert!(collect()?.errors.is_empty());
    assert_eq!(owners()?, 0);
    assert_eq!(db.generation_output_artifacts(&producer)?, original);
    assert!(db.verify_generation_head(&producer)?);
    assert!(db.verify_generation_head(&counts)?);
    Ok(())
}

#[test]
fn purged_input_proof_survives_replacement_of_both_current_heads() -> Result<()> {
    use crate::{
        generations::GenerationGcOptions,
        shared_store::{GcOptions, SharedStore},
    };
    let (root, db, producer, counts) = setup()?;
    let shared = root.path().join("global");
    drop(migrate_inputs(&db, &shared, &producer)?);
    for purge_expired in [false, true] {
        assert_eq!(clean_pair(&db, purge_expired)?.entries.len(), 2);
    }
    // Supersede both heads through normal publication. The old count consumer
    // must remain reachable as absence evidence even after its payload owners
    // can be collected; physical sharing does not authorize pruning that proof.
    publish_download(
        &db,
        (RunState::QuantDone, RunState::Verified),
        &"c".repeat(64),
        [
            (ArtifactKind::FastqR1, "R1.fastq", "new R1.fastq"),
            (ArtifactKind::FastqR2, "R2.fastq", "new R2.fastq"),
        ],
    )?;
    let current = publish_counts(&db, &[], "independent counts")?;
    let store = SharedStore::open(&shared)?;
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    for purge_expired in [false, true] {
        let retired = db.generation_gc(GenerationGcOptions {
            apply: true,
            purge_expired,
            trash_days: 0,
        })?;
        assert!(
            !retired.busy && retired.errors.is_empty(),
            "{:?}",
            retired.errors
        );
        for old in [&producer, &counts] {
            assert!(
                retired
                    .entries
                    .iter()
                    .any(|entry| entry.generation_id == old.generation_id
                        && entry.state == "LIVE"
                        && entry.action == "held_reachable")
            );
            assert!(db.verify_generation_head(old)?);
        }
        let collected = store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        assert!(collected.errors.is_empty());
        assert!(
            collected
                .entries
                .iter()
                .all(|entry| entry.diagnostics.is_empty())
        );
        assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 0);
        assert!(db.verify_generation_head(&current)?);
    }
    Ok(())
}
