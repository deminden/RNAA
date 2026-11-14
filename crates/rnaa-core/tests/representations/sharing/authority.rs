use super::*;

#[test]
fn missing_corrupt_or_misclassified_representation_authority_never_releases_its_owner() -> Result<()>
{
    for mode in [
        "missing-share",
        "missing-local",
        "descriptor",
        "digest",
        "tag",
        "missing-table",
        "missing-interior-migration",
        "missing-sharing-migration",
    ] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let (head, local) = local(&db, b"Controlled mandatory authority fixture")?;
        let original = frozen_science(&db, &head.generation_id)?;
        let target = root.path().join("shared");
        drop(db.share_representation(
            local.operation_id(),
            &target,
            &config(root.path()),
            &|| Ok(()),
        )?);
        let store = SharedStore::open(&target)?;
        let blob = blob_path(&store, &local.conversion().derived.checksum);
        let bytes = fs::read(&blob)?;
        let conn = Connection::open(db.path())?;
        // Deliberately model externally damaged metadata, including a missing
        // required local row. Normal project writers enforce this foreign key.
        conn.pragma_update(None, "foreign_keys", false)?;
        let global = Connection::open(target.join("catalog.sqlite3"))?;
        match mode {
            "missing-share" => {
                conn.execute("DELETE FROM generation_shared_representations", [])?;
            }
            "missing-local" => {
                conn.execute("DELETE FROM generation_representations", [])?;
            }
            "descriptor" => {
                conn.execute(
                    "UPDATE generation_shared_representations SET descriptor_json='{}'",
                    [],
                )?;
            }
            "digest" => {
                global.execute("UPDATE owners SET authority_sha256=?1", ["f".repeat(64)])?;
            }
            "tag" => {
                global.execute(
                    "UPDATE owners SET authority='ARTIFACT',authority_sha256=NULL",
                    [],
                )?;
            }
            "missing-table" => {
                conn.execute_batch("DROP TABLE generation_shared_representations")?
            }
            "missing-interior-migration" => {
                conn.execute(
                    "DELETE FROM schema_migrations WHERE version='0016_scientific_requests'",
                    [],
                )?;
            }
            "missing-sharing-migration" => {
                conn.execute(
                    "DELETE FROM schema_migrations WHERE version='0025_shared_representations'",
                    [],
                )?;
            }
            _ => unreachable!(),
        }
        let report = store.gc(collect())?;
        assert_eq!(report.entries[0].action, "held_owned", "{mode}");
        assert_eq!(report.entries[0].owners, 1, "{mode}");
        assert!(!report.entries[0].diagnostics.is_empty(), "{mode}");
        assert_eq!(fs::read(&blob)?, bytes, "{mode}");
        assert_eq!(owner_state(&store)?.as_deref(), Some("COMMITTED"), "{mode}");
        assert_eq!(
            frozen_science(&db, &head.generation_id)?,
            original,
            "{mode}"
        );
    }
    Ok(())
}

#[test]
fn pending_share_roots_old_generation_and_blocks_older_retirement_writers() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (head, local) = local(&db, b"Controlled pending ancestry fixture")?;
    let target = root.path().join("shared");
    assert!(
        db.share_representation(local.operation_id(), &target, &config(root.path()), &|| {
            if project_state(&db)?.is_some() {
                bail!("stop after real project intent");
            }
            Ok(())
        })
        .is_err()
    );
    publish(&db)?;
    let report = db.generation_gc(GenerationGcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert!(head.payload_path.is_dir());
    assert!(local.conversion().derived.matches_file()?);
    let conn = Connection::open(db.path())?;
    assert_eq!(
        conn.query_row(
            "SELECT COUNT(*) FROM generation_retirements WHERE generation_id=?1",
            [&head.generation_id],
            |r| r.get::<_, i64>(0)
        )?,
        0
    );
    // An old writer does not call the new graph code. The persistent trigger
    // must refuse its durable intent before any original/derived directory move.
    let result = conn.execute("INSERT INTO generation_retirements(project_id,generation_id,state,inventory_sha256,artifacts_sha256,payload_inventory_json,seal_sha256,operation_id,trashed_at_ms,purge_after_ms) VALUES (?1,?2,'TRASHING',?3,?4,'[]',?3,'older-writer',0,0)", rusqlite::params![db.project_id(),head.generation_id,"1".repeat(64),"2".repeat(64)]);
    assert!(
        format!(
            "{}",
            result.err().context("old writer bypassed pending share")?
        )
        .contains("pending representation sharing")
    );
    assert!(head.payload_path.is_dir());
    Ok(())
}

#[test]
fn legacy_local_snapshot_is_accepted_but_cannot_hide_new_shared_ownership() -> Result<()> {
    for shared in [false, true] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let (head, local) = local(&db, b"Controlled snapshot compatibility fixture")?;
        let target = root.path().join("shared");
        if shared {
            drop(db.share_representation(
                local.operation_id(),
                &target,
                &config(root.path()),
                &|| Ok(()),
            )?);
        }
        publish(&db)?;
        let options = GenerationGcOptions {
            apply: true,
            purge_expired: false,
            trash_days: 0,
        };
        assert!(db.generation_gc(options)?.errors.is_empty());
        let conn = Connection::open(db.path())?;
        let json: String = conn.query_row(
            "SELECT representations_json FROM generation_retirements WHERE generation_id=?1",
            [&head.generation_id],
            |r| r.get(0),
        )?;
        let snapshot: serde_json::Value = serde_json::from_str(&json)?;
        assert_eq!(snapshot["schema_version"], 2);
        conn.execute(
            "UPDATE generation_retirements SET representations_json=?1 WHERE generation_id=?2",
            rusqlite::params![
                serde_json::to_string(&snapshot["local"])?,
                head.generation_id
            ],
        )?;
        if shared {
            assert!(db.generation_restore(&head.generation_id).is_err());
            assert!(
                db.generation_gc(GenerationGcOptions {
                    purge_expired: true,
                    ..options
                })
                .is_err()
            );
            let store = SharedStore::open(&target)?;
            assert_eq!(store.gc(collect())?.entries[0].action, "held_owned");
            assert!(blob_path(&store, &local.conversion().derived.checksum).is_file());
        } else {
            db.generation_restore(&head.generation_id)?;
            assert!(local.conversion().derived.matches_file()?);
        }
    }
    Ok(())
}
