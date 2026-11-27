use super::support::*;
use rnaa_storage::error::{Condition, condition};
use std::{
    sync::atomic::{AtomicBool, Ordering::Relaxed},
    time::Duration,
};

#[test]
fn payload_catalog_growth_during_execution_is_rejected_before_owned_path_allocation() -> Result<()>
{
    let (root, db) = temporary_project()?;
    let head = publish(&db, OutputGroup::De)?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let config = resources(root.path());
    let changed = AtomicBool::new(false);
    let probe = || {
        let catalog = store.join("catalog.sqlite3");
        if !changed.load(Relaxed) && catalog.exists() {
            let conn = Connection::open_with_flags(&catalog, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
            let hashes = conn
                .prepare("SELECT sha256 FROM blobs")?
                .query_map([], |r| r.get::<_, String>(0))?
                .collect::<rusqlite::Result<Vec<_>>>()?;
            if hashes.iter().any(|hash| blob_path(&store, hash).exists()) {
                // Deliberately bypass cooperative maintenance exclusion to
                // model an external catalog edit after shared preparation.
                let conn = Connection::open(db.path())?;
                conn.execute(
                    "UPDATE artifact_generations SET payload_path=?1 WHERE generation_id=?2",
                    rusqlite::params!["x".repeat(1024 * 1024), head.generation_id],
                )?;
                changed.store(true, Relaxed);
            }
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &fence)
        .err()
        .expect("oversized substituted payload path must fail");
    assert!(changed.load(Relaxed));
    assert_eq!(
        condition(&error),
        Some(Condition::ResourceRefused),
        "{error:#}"
    );
    let conn = Connection::open(db.path())?;
    conn.execute(
        "UPDATE artifact_generations SET payload_path=?1 WHERE generation_id=?2",
        rusqlite::params![head.payload_path.display().to_string(), head.generation_id],
    )?;
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&head)?);
    assert!(
        rnaa_storage::resources::ResourcePool::open(Path::new(&config.pool_root))?
            .snapshot()?
            .reservations
            .is_empty()
    );
    let resumed = migrate(&db, &store, &[], true)?;
    assert_eq!(resumed.report().entries.len(), 3);
    assert_eq!(frozen(&db)?, original);
    Ok(())
}

#[test]
fn scoped_metadata_plans_include_views_and_reject_oversized_descriptors_before_decoding()
-> Result<()> {
    let (root, db) = temporary_project()?;
    publish(&db, OutputGroup::Quant)?;
    publish(&db, OutputGroup::De)?;
    let analysis = db.analysis_metadata_plan(false)?;
    let quant = db.quant_metadata_plan()?;
    let run = db.extraction_metadata_plan("RUN", None)?;
    let publication = db.publication_metadata_plan()?;
    let store = root.path().join("global");
    drop(migrate(&db, &store, &[], true)?);
    let after = db.analysis_metadata_plan(false)?;
    assert!(after.memory_bytes > analysis.memory_bytes);
    assert!(db.quant_metadata_plan()?.memory_bytes > quant.memory_bytes);
    assert!(db.extraction_metadata_plan("RUN", None)?.memory_bytes > run.memory_bytes);
    assert!(db.publication_metadata_plan()?.memory_bytes > publication.memory_bytes);
    let bounded = db.with_inspection_limits(after.limits)?;
    assert!(
        bounded
            .list_artifacts()?
            .iter()
            .filter(|r| r.kind != ArtifactKind::Manifest)
            .all(|r| r.blob_id.is_some())
    );
    let before = associations(&db)?;
    let conn = Connection::open(db.path())?;
    let original = frozen(&db)?;
    // Oversized but well-formed JSON must fail the borrowed-cell byte cap,
    // independently of checksum and descriptor-shape validation.
    conn.execute(
        "UPDATE generation_shared_views SET descriptor_json=?1",
        [format!("{{\"oversized\":\"{}\"}}", "x".repeat(32 * 1024))],
    )?;
    let error = bounded.list_artifacts().unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::ResourceRefused),
        "{error:#}"
    );
    assert_eq!(frozen(&db)?, original);
    assert_eq!(
        SharedStore::open(&store)?
            .status()?
            .iter()
            .map(|b| b.owners)
            .sum::<u64>(),
        before.len() as u64
    );
    Ok(())
}

#[test]
fn artifact_lists_reject_multiple_generation_owners_for_one_view() -> Result<()> {
    let (root, db) = temporary_project()?;
    let quant = publish(&db, OutputGroup::Quant)?;
    let de = publish(&db, OutputGroup::De)?;
    migrate(
        &db,
        &root.path().join("global"),
        std::slice::from_ref(&quant.generation_id),
        true,
    )?;
    let artifacts = db.list_artifacts_for_run(Some("RUN"))?;
    assert!(artifacts.iter().any(|record| record.blob_id.is_some()));

    Connection::open(db.path())?.execute(
        "INSERT INTO generation_shared_views
         SELECT project_id, ?1, artifact_path, descriptor_json, descriptor_sha256, state,
                method, view_identity_json FROM generation_shared_views WHERE generation_id=?2",
        rusqlite::params![de.generation_id, quant.generation_id],
    )?;
    for filter in [None, Some("RUN")] {
        let error = db.list_artifacts_for_run(filter).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    }
    assert!(db.list_artifacts_for_run(Some("OTHER"))?.is_empty());
    Ok(())
}

#[test]
fn metadata_only_input_and_numerical_generations_have_explicit_skip_reasons() -> Result<()> {
    let (root, db) = temporary_project()?;
    // Establish a real run subject for the non-numerical download fixture.
    let quant = publish(&db, OutputGroup::Quant)?;
    let mut skipped = Vec::new();
    for (group, stage, run) in [
        (OutputGroup::Download, "download", Some("RUN")),
        (OutputGroup::De, "deseq2", None),
    ] {
        let mut lease =
            JobLease::try_acquire(&db, stage.parse().unwrap(), run, &[RunState::QuantDone])?
                .unwrap();
        let owned = lease.database();
        owned.set_job_request(&"a".repeat(64))?;
        let mut generation = Generation::begin(&owned, group)?;
        let path = generation
            .head()
            .payload_path
            .join(group.as_str())
            .join("manifest.json");
        fs::write(&path, b"{}")?;
        let file = ManifestArtifact::snapshot("MANIFEST", &path)?;
        let record = ArtifactRecord::local(db.project_id(), run, ArtifactKind::Manifest, file);
        generation.seal(&[path], &"a".repeat(64))?;
        generation.commit(&[record], |_| Ok(()))?;
        skipped.push(generation.head().generation_id.clone());
        lease.finish(JobOutcome::Succeeded, None)?;
    }
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let report = migrate(&db, &store, &skipped, true)?;
    assert!(report.report().entries.is_empty());
    assert_eq!(report.report().skipped_generations.len(), 2);
    for id in &skipped {
        assert_eq!(
            report.report().skipped_generations[id],
            "no eligible present input/reference/numerical files"
        );
    }
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&quant)?);
    Ok(())
}

#[test]
fn generation_filters_are_exact_and_invalid_selections_publish_nothing() -> Result<()> {
    let (root, db) = temporary_project()?;
    let older = publish(&db, OutputGroup::De)?;
    let current = publish(&db, OutputGroup::De)?;
    let current_private = current.payload_path.join("de/private.tsv");
    let before = current_private.metadata()?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    for ids in [
        vec!["invalid".into()],
        vec![uuid::Uuid::new_v4().to_string()],
        vec![older.generation_id.clone(), older.generation_id.clone()],
    ] {
        assert!(migrate(&db, &store, &ids, true).is_err());
        assert!(!store.exists());
        assert!(associations(&db)?.is_empty());
    }
    for apply in [false, true] {
        let report = migrate(
            &db,
            &store,
            std::slice::from_ref(&older.generation_id),
            apply,
        )?;
        let entries = &report.report().entries;
        assert_eq!(entries.len(), 3);
        assert!(
            entries
                .iter()
                .all(|entry| entry.generation_id == older.generation_id)
        );
    }
    assert_eq!(associations(&db)?.len(), 3);
    let after = current_private.metadata()?;
    assert!(after.permissions().readonly());
    assert_eq!((before.dev(), before.ino()), (after.dev(), after.ino()));
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&older)? && db.verify_generation_head(&current)?);
    Ok(())
}
