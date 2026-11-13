use super::support::*;
use rusqlite::params;

#[test]
fn corrupt_or_missing_operational_receipts_hold_committed_global_owners() -> Result<()> {
    for damage in ["checksum", "missing", "original_registry"] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        publish(&db, OutputGroup::Corr)?;
        let store = root.path().join("global");
        drop(db.migrate_retained_views(&store, &[], true, &resources(root.path()), &|| Ok(()))?);
        let conn = Connection::open(db.path())?;
        match damage {
            "checksum" => {
                conn.execute(
                    "UPDATE generation_shared_views SET descriptor_sha256=?1",
                    ["0".repeat(64)],
                )?;
            }
            "missing" => {
                conn.execute("DELETE FROM generation_shared_views", [])?;
            }
            "original_registry" => {
                conn.execute("UPDATE artifact_generations SET artifacts_json=replace(artifacts_json,'+00:00','-00:00')",[])?;
            }
            _ => unreachable!(),
        }
        let global = SharedStore::open(&store)?;
        let report = global.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        assert!(
            report
                .entries
                .iter()
                .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty()),
            "{damage}"
        );
        let status = global.status()?;
        assert_eq!(status[0].owners, 2, "{damage}");
        assert_eq!(status[0].state, "LIVE", "{damage}");
        assert!(blob_path(&store, &status[0].sha256).exists());
        if damage != "missing" {
            assert!(
                db.migrate_retained_views(&store, &[], true, &resources(root.path()), &|| Ok(()))
                    .is_err()
            );
        }
    }
    Ok(())
}

#[test]
fn an_incoming_verified_owner_revives_pending_collection_without_reading_foreign_projects()
-> Result<()> {
    for (state, location) in [
        ("LIVE", "missing"),
        ("LIVE", "trash"),
        ("TRASHING", "live"),
        ("TRASHING", "trash"),
        ("RESTORING", "live"),
        ("RESTORING", "trash"),
        ("TRASHED", "trash"),
        ("DELETING", "trash"),
        ("DELETING", "missing"),
        ("DELETED", "missing"),
    ] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db, OutputGroup::De)?;
        let original = frozen(&db)?;
        let config = resources(root.path());
        let shared_root = root.path().join("global");
        let migrated = db.migrate_retained_views(&shared_root, &[], true, &config, &|| Ok(()))?;
        let hashes: Vec<_> = migrated
            .report()
            .entries
            .iter()
            .map(|e| e.sha256.clone())
            .collect();
        drop(migrated);
        let receipts = associations(&db)?;
        let conn = Connection::open(shared_root.join("catalog.sqlite3"))?;
        // An absent foreign catalog must neither block this non-destructive
        // incoming handoff nor be treated as evidence that its owner is gone.
        let foreign = root.path().join("offline-project/rnaa.sqlite3");
        for hash in hashes.iter().collect::<std::collections::BTreeSet<_>>() {
            let live = blob_path(&shared_root, hash);
            if location == "trash" {
                fs::rename(
                    &live,
                    shared_root.join("trash").join(format!("{hash}.blob")),
                )?;
            } else if location == "missing" {
                fs::remove_file(&live)?;
            }
            conn.execute(
                "UPDATE blobs SET state=?1,trashed_at_ms=0,purge_after_ms=1 WHERE sha256=?2",
                params![state, hash],
            )?;
            conn.execute("INSERT INTO owners(sha256,project_db,project_id,artifact_path,state,created_at) VALUES (?1,?2,'offline','missing','COMMITTED','2026-01-01T00:00:00Z')",params![hash,foreign.display().to_string()])?;
        }
        let resumed = db.migrate_retained_views(&shared_root, &[], true, &config, &|| Ok(()))?;
        assert_eq!(resumed.report().entries.len(), 3, "{state}/{location}");
        assert!(
            resumed
                .report()
                .entries
                .iter()
                .all(|e| e.action == "already_shared"),
            "{state}/{location}"
        );
        drop(resumed);
        assert!(!foreign.exists());
        assert_eq!(associations(&db)?, receipts, "{state}/{location}");
        assert_eq!(frozen(&db)?, original, "{state}/{location}");
        assert!(db.verify_generation_head(&head)?, "{state}/{location}");
        let store = SharedStore::open(&shared_root)?;
        let status = store.status()?;
        assert!(
            status
                .iter()
                .all(|b| b.state == "LIVE" && b.prepared_owners == 0)
        );
        assert_eq!(status.iter().map(|b| b.owners).sum::<u64>(), 5);
        let gc = store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        assert!(
            gc.entries
                .iter()
                .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
        );
        assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 5);
    }
    Ok(())
}

#[test]
fn ambiguous_or_unindexed_trash_is_preserved_before_global_catalog_mutation() -> Result<()> {
    for unindexed in [false, true] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db, OutputGroup::Corr)?;
        let config = resources(root.path());
        let store = root.path().join("global");
        let report = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
        let hash = report.report().entries[0].sha256.clone();
        drop(report);
        let receipts = associations(&db)?;
        let original = frozen(&db)?;
        let live = blob_path(&store, &hash);
        let trash = store.join("trash").join(format!("{hash}.blob"));
        fs::copy(&live, &trash)?;
        let conn = Connection::open(store.join("catalog.sqlite3"))?;
        if unindexed {
            conn.execute("DELETE FROM owners", [])?;
            conn.execute("DELETE FROM blobs", [])?;
            fs::remove_file(&live)?;
        } else {
            conn.execute("UPDATE blobs SET state='TRASHING'", [])?;
        }
        let before: (i64, i64) = conn.query_row(
            "SELECT (SELECT count(*) FROM blobs),(SELECT count(*) FROM owners)",
            [],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )?;
        let error = db
            .migrate_retained_views(&store, &[], true, &config, &|| Ok(()))
            .err()
            .expect("ambiguous storage must fail");
        assert!(format!("{error:#}").contains("ambiguous or unindexed shared trash"));
        let after: (i64, i64) = conn.query_row(
            "SELECT (SELECT count(*) FROM blobs),(SELECT count(*) FROM owners)",
            [],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )?;
        assert_eq!(after, before);
        assert_eq!(fs::read(&trash)?, COMMON);
        assert_eq!(live.exists(), !unindexed);
        assert_eq!(associations(&db)?, receipts);
        assert_eq!(frozen(&db)?, original);
        assert!(db.verify_generation_head(&head)?);
    }
    Ok(())
}

#[test]
fn corrupt_project_payload_is_never_restored_from_a_healthy_global_blob() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db, OutputGroup::De)?;
    let store = root.path().join("global");
    let config = resources(root.path());
    let report = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    let path = PathBuf::from(&report.report().entries[0].path);
    let blob = report.report().entries[0].shared_path.clone();
    drop(report);
    let receipts = associations(&db)?;
    let original = frozen(&db)?;
    let mut damaged = fs::read(&path)?;
    damaged[0] ^= 1;
    fs::set_permissions(&path, fs::Permissions::from_mode(0o600))?;
    fs::write(&path, &damaged)?;
    assert!(
        db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))
            .is_err()
    );
    assert_eq!(fs::read(&path)?, damaged);
    assert_ne!(fs::read(&blob)?, damaged);
    assert_eq!(associations(&db)?, receipts);
    assert_eq!(frozen(&db)?, original);
    assert!(!db.verify_generation_head(&head)?);
    let gc = SharedStore::open(&store)?.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    Ok(())
}
