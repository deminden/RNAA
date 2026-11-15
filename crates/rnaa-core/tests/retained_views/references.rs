//! Original typed byte-ownership fixtures, separate from native index qualification.
use super::support::*;

fn publish_reference(db: &Database) -> Result<GenerationHead> {
    let lease = JobLease::try_acquire_reference(db, "reference-fixture")?.unwrap();
    let owned = lease.database();
    owned.set_job_request(&"a".repeat(64))?;
    let mut generation = Generation::begin(&owned, OutputGroup::Refs, "refs")?;
    let directory = generation.head().payload_path.join("refs");
    fs::create_dir_all(&directory)?;
    let mut paths = Vec::new();
    let mut records = Vec::new();
    for (kind, name) in [
        (ArtifactKind::ReferenceCdna, "transcriptome.fa"),
        (ArtifactKind::ReferenceGtf, "annotations.gtf"),
        (ArtifactKind::ReferenceIndex, "kallisto.index"),
        (ArtifactKind::ReferenceTx2Gene, "tx2gene.tsv"),
        (ArtifactKind::ReferenceGeneAnnotation, "gene_annotation.tsv"),
        (ArtifactKind::Manifest, "manifest.json"),
    ] {
        let path = directory.join(name);
        fs::write(&path, name.as_bytes())?;
        let file = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        records.push(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: None,
            kind,
            path: file.path,
            blob_id: None,
            shared_path: None,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
            created_at: now_rfc3339(),
        });
        paths.push(path);
    }
    let unregistered = directory.join("unregistered.fasta");
    fs::write(
        &unregistered,
        b"sealed ownership is not an inferred scientific role",
    )?;
    paths.push(unregistered.clone());
    generation.seal(&paths, &"a".repeat(64))?;
    generation.commit(&records, |_| Ok(()))?;
    let head = generation.head().clone();
    lease.finish_and_release(JobOutcome::Succeeded, None)?;
    Ok(head)
}

#[test]
fn retained_reference_views_cover_exact_typed_payloads_without_promoting_metadata_or_unregistered_files()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish_reference(&db)?;
    let directory = head.payload_path.join("refs");
    let unregistered = directory.join("unregistered.fasta");
    let original = frozen(&db)?;
    let excluded = [directory.join("manifest.json"), unregistered];
    let excluded = excluded
        .iter()
        .map(|p| {
            let m = p.metadata()?;
            Ok((p.clone(), (m.dev(), m.ino()), fs::read(p)?))
        })
        .collect::<Result<Vec<_>>>()?;
    let store = root.path().join("store");
    let policy = resources(root.path());
    let selected = [head.generation_id.clone()];
    let preview = db.migrate_retained_views(&store, &selected, false, &policy, &|| Ok(()))?;
    assert_eq!(preview.report().entries.len(), 5);
    assert!(!store.exists());
    drop(preview);
    let migrated = db.migrate_retained_views(&store, &selected, true, &policy, &|| Ok(()))?;
    let mut identities = std::collections::BTreeMap::new();
    assert_eq!(migrated.report().entries.len(), 5);
    for entry in &migrated.report().entries {
        assert!(entry.role.starts_with("REFERENCE_"));
        let local = Path::new(&entry.path).metadata()?;
        let shared = entry.shared_path.metadata()?;
        assert!(local.permissions().readonly() && shared.permissions().readonly());
        assert_eq!((local.nlink(), shared.nlink()), (1, 1));
        assert_ne!((local.dev(), local.ino()), (shared.dev(), shared.ino()));
        identities.insert(entry.path.clone(), (local.dev(), local.ino()));
    }
    drop(migrated);
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&head)?);
    for (path, id, bytes) in excluded {
        let m = path.metadata()?;
        assert_eq!((m.dev(), m.ino()), id);
        assert_eq!(fs::read(path)?, bytes);
    }
    let repeated = db.migrate_retained_views(&store, &selected, true, &policy, &|| Ok(()))?;
    assert!(
        repeated
            .report()
            .entries
            .iter()
            .all(|e| e.action == "already_shared")
    );
    for (path, id) in identities {
        let m = fs::metadata(path)?;
        assert_eq!((m.dev(), m.ino()), id);
    }
    drop(repeated);
    let store = SharedStore::open(&store)?;
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 5);
    let gc = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.errors.is_empty());
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn retired_reference_views_keep_every_owner_through_restore_until_verified_purge() -> Result<()> {
    use rnaa_core::generations::GenerationGcOptions;
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let old = publish_reference(&db)?;
    let current = publish_reference(&db)?;
    let original = frozen(&db)?;
    let config = resources(root.path());
    let shared = root.path().join("global");
    drop(db.migrate_retained_views(&shared, &[], true, &config, &|| Ok(()))?);
    let store = SharedStore::open(&shared)?;
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 10);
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
    let gc = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.errors.is_empty());
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 10);
    db.generation_restore(&old.generation_id)?;
    assert!(db.verify_generation_head(&old)?);
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&current)?);
    let retired = db.generation_gc(options)?;
    assert!(!retired.busy && retired.errors.is_empty());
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
    let gc = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.errors.is_empty());
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 5);
    assert!(db.verify_generation_head(&current)?);
    Ok(())
}
