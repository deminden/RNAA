//! Storage tests use labelled controlled bytes, not a scientific/HDF5 oracle.
use super::{storage_support::*, support::*};
use anyhow::Result;
use rnaa_core::{Database, ProjectConfig, generations::GenerationGcOptions};
use std::{fs, path::Path};

#[test]
fn completed_representations_retire_restore_and_purge_with_original_generation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled retained representation fixture")?;
    let resources = resources(root.path())?;
    let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let converted = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    drop(source);
    drop(s);
    publish(&db)?;
    let options = GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 0,
    };
    let report = db.generation_gc(options)?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert!(!Path::new(&converted.conversion().derived.path).exists());
    let trash = root
        .path()
        .join("trash/generations")
        .join(&head.generation_id)
        .join("representations")
        .join(converted.operation_id())
        .join("values.h5");
    assert!(trash.is_file());
    db.generation_restore(&head.generation_id)?;
    assert!(converted.conversion().derived.matches_file()?);
    db.generation_gc(options)?;
    let report = db.generation_gc(GenerationGcOptions {
        purge_expired: true,
        ..options
    })?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert!(!trash.exists());
    assert!(!head.payload_path.parent().unwrap().exists());
    assert!(db.generation_restore(&head.generation_id).is_err());
    Ok(())
}

#[test]
fn altered_retired_derived_bytes_and_catalog_snapshots_block_restore_and_purge() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled corruption preservation fixture")?;
    let resources = resources(root.path())?;
    let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let published = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    drop(source);
    drop(s);
    publish(&db)?;
    let options = GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 0,
    };
    assert!(db.generation_gc(options)?.errors.is_empty());
    let container = root
        .path()
        .join("trash/generations")
        .join(&head.generation_id);
    let file = container
        .join("representations")
        .join(published.operation_id())
        .join("values.h5");
    let original = fs::read(&file)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600))?;
    }
    fs::write(&file, vec![b'!'; original.len()])?;
    let mut permissions = file.metadata()?.permissions();
    permissions.set_readonly(true);
    fs::set_permissions(&file, permissions)?;
    assert!(db.generation_restore(&head.generation_id).is_err());
    assert!(
        db.generation_gc(GenerationGcOptions {
            purge_expired: true,
            ..options
        })
        .is_err()
    );
    assert!(container.exists());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600))?;
    }
    fs::write(&file, &original)?;
    let mut permissions = file.metadata()?.permissions();
    permissions.set_readonly(true);
    fs::set_permissions(&file, permissions)?;
    let conn = rusqlite::Connection::open(db.path())?;
    conn.execute(
        "UPDATE generation_retirements SET representations_json=NULL WHERE generation_id=?1",
        [&head.generation_id],
    )?;
    assert!(db.generation_restore(&head.generation_id).is_err());
    assert!(
        db.generation_gc(GenerationGcOptions {
            purge_expired: true,
            ..options
        })
        .is_err()
    );
    assert!(container.exists());
    Ok(())
}

#[test]
fn only_an_existing_purge_intent_authorizes_missing_representation_files() -> Result<()> {
    for authorized in [false, true] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db)?;
        let original = frozen_science(&db, &head.generation_id)?;
        let receipt = fixture_candidate(&db, &head, b"Controlled partial-purge fixture")?;
        let resources = resources(root.path())?;
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        let published = publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(()),
        )?;
        drop(source);
        drop(s);
        publish(&db)?;
        let options = GenerationGcOptions {
            apply: true,
            purge_expired: false,
            trash_days: 0,
        };
        assert!(db.generation_gc(options)?.errors.is_empty());
        let container = root
            .path()
            .join("trash/generations")
            .join(&head.generation_id);
        if authorized {
            rusqlite::Connection::open(db.path())?.execute("UPDATE generation_retirements SET state='PURGING' WHERE generation_id=?1 AND state='TRASHED'",[&head.generation_id])?;
        }
        fs::remove_file(
            container
                .join("representations")
                .join(published.operation_id())
                .join("values.h5"),
        )?;
        let result = db.generation_gc(GenerationGcOptions {
            purge_expired: true,
            ..options
        });
        if authorized {
            assert!(result?.errors.is_empty());
            assert!(!container.exists());
        } else {
            assert!(result.is_err());
            assert!(container.join("payload").is_dir());
        }
        assert_eq!(frozen_science(&db, &head.generation_id)?, original);
    }
    Ok(())
}
