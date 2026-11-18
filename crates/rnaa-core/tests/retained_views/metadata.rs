use super::support::*;
use std::cell::Cell;

#[test]
fn payload_catalog_growth_during_execution_is_rejected_before_owned_path_allocation() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db, OutputGroup::De)?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let config = resources(root.path());
    let changed = Cell::new(false);
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &|| {
            let catalog = store.join("catalog.sqlite3");
            if !changed.get() && catalog.exists() {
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
                    changed.set(true);
                }
            }
            Ok(())
        })
        .err()
        .expect("oversized substituted payload path must fail");
    assert!(changed.get());
    assert!(
        format!("{error:#}").contains("catalog JSON exceeds its admitted inspection byte limit"),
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
        rnaa_core::resources::ResourcePool::open(Path::new(&config.pool_root))?
            .snapshot()?
            .reservations
            .is_empty()
    );
    let resumed = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert_eq!(resumed.report().entries.len(), 3);
    assert_eq!(frozen(&db)?, original);
    Ok(())
}

#[test]
fn scoped_metadata_plans_include_views_and_reject_oversized_descriptors_before_decoding()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    publish(&db, OutputGroup::Quant)?;
    publish(&db, OutputGroup::De)?;
    let analysis = db.analysis_metadata_plan()?;
    let quant = db.quant_metadata_plan()?;
    let run = db.run_generation_metadata_plan("RUN")?;
    let publication = db.publication_metadata_plan()?;
    let store = root.path().join("global");
    drop(db.migrate_retained_views(&store, &[], true, &resources(root.path()), &|| Ok(()))?);
    let after = db.analysis_metadata_plan()?;
    assert!(after.memory_bytes > analysis.memory_bytes);
    assert!(db.quant_metadata_plan()?.memory_bytes > quant.memory_bytes);
    assert!(db.run_generation_metadata_plan("RUN")?.memory_bytes > run.memory_bytes);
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
    assert!(
        format!("{error:#}").contains("retained-view catalog text exceeds its admitted byte limit")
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
fn metadata_only_input_and_numerical_generations_have_explicit_skip_reasons() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    // Establish a real run subject for the non-numerical download fixture.
    let quant = publish(&db, OutputGroup::Quant)?;
    let mut skipped = Vec::new();
    for (group, stage, run) in [
        (OutputGroup::Download, "download", Some("RUN")),
        (OutputGroup::De, "deseq2", None),
    ] {
        let mut lease = JobLease::try_acquire(
            &db,
            rnaa_core::jobs::JobStage::parse(stage).unwrap(),
            run,
            &[RunState::QuantDone],
        )?
        .unwrap();
        let owned = lease.database();
        owned.set_job_request(&"a".repeat(64))?;
        let mut generation = Generation::begin(&owned, group, stage)?;
        let path = generation
            .head()
            .payload_path
            .join(group.as_str())
            .join("manifest.json");
        fs::write(&path, b"{}")?;
        let file = ManifestArtifact::snapshot("MANIFEST", &path)?;
        let record = ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: run.map(Into::into),
            kind: ArtifactKind::Manifest,
            path: file.path,
            blob_id: None,
            shared_path: None,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
            created_at: now_rfc3339(),
        };
        generation.seal(&[path], &"a".repeat(64))?;
        generation.commit(&[record], |_| Ok(()))?;
        skipped.push(generation.head().generation_id.clone());
        lease.finish(JobOutcome::Succeeded, None)?;
    }
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let report =
        db.migrate_retained_views(&store, &skipped, true, &resources(root.path()), &|| Ok(()))?;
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
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let older = publish(&db, OutputGroup::De)?;
    let current = publish(&db, OutputGroup::De)?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let config = resources(root.path());
    for ids in [
        vec!["invalid".into()],
        vec![uuid::Uuid::new_v4().to_string()],
        vec![older.generation_id.clone(), older.generation_id.clone()],
    ] {
        assert!(
            db.migrate_retained_views(&store, &ids, true, &config, &|| Ok(()))
                .is_err()
        );
        assert!(!store.exists());
        assert!(associations(&db)?.is_empty());
    }
    let preview = db.migrate_retained_views(
        &store,
        std::slice::from_ref(&older.generation_id),
        false,
        &config,
        &|| Ok(()),
    )?;
    assert_eq!(preview.report().entries.len(), 3);
    assert!(
        preview
            .report()
            .entries
            .iter()
            .all(|e| e.generation_id == older.generation_id)
    );
    drop(preview);
    let applied = db.migrate_retained_views(
        &store,
        std::slice::from_ref(&older.generation_id),
        true,
        &config,
        &|| Ok(()),
    )?;
    assert_eq!(applied.report().entries.len(), 3);
    assert!(
        applied
            .report()
            .entries
            .iter()
            .all(|e| e.generation_id == older.generation_id)
    );
    drop(applied);
    assert_eq!(associations(&db)?.len(), 3);
    assert!(
        !current
            .payload_path
            .join("de/private.tsv")
            .metadata()?
            .permissions()
            .readonly()
    );
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&older)? && db.verify_generation_head(&current)?);
    Ok(())
}
