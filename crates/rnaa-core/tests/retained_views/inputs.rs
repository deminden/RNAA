//! Typed byte-ownership fixtures, not a claim of native SRA decoding or trimming.
use super::support::*;
use rnaa_core::{LibraryLayout, RunRecord};

const READS: &[u8] = b"@read\nACGT\n+\nIIII\n";

fn publish_input(
    db: &Database,
    group: OutputGroup,
    run: &str,
    kinds: &[ArtifactKind],
) -> Result<(GenerationHead, Vec<PathBuf>)> {
    db.upsert_run(&RunRecord {
        project_id: db.project_id().into(),
        study_accession: "fixture".into(),
        source_study_accession: None,
        run_accession: run.into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: LibraryLayout::Paired,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Verified,
        last_error: None,
        updated_at: now_rfc3339(),
    })?;
    let lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::parse(group.as_str()).unwrap(),
        Some(run),
        &[RunState::Verified],
    )?
    .unwrap();
    let owned = lease.database();
    owned.set_job_request(&"a".repeat(64))?;
    let mut generation = Generation::begin(&owned, group, group.as_str())?;
    let mut records = Vec::new();
    let mut paths = Vec::new();
    for kind in kinds.iter().copied().chain([
        ArtifactKind::Manifest,
        ArtifactKind::PreprocessReport,
        // A valid scientific type for another group must not be promoted.
        ArtifactKind::Counts,
    ]) {
        let path = generation.head().payload_path.join(kind.as_str());
        fs::write(
            &path,
            if kind == ArtifactKind::Sra {
                b"protocol-only archive"
            } else {
                READS
            },
        )?;
        let file = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        records.push(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some(run.into()),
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
    let unregistered = generation.head().payload_path.join("unregistered.fastq");
    fs::write(&unregistered, READS)?;
    paths.push(unregistered);
    generation.seal(&paths, &"a".repeat(64))?;
    generation.commit(&records, |db| {
        db.set_run_state(run, RunState::Verified, None)
    })?;
    let head = generation.head().clone();
    let excluded = paths.into_iter().skip(kinds.len()).collect();
    lease.finish_and_release(JobOutcome::Succeeded, None)?;
    Ok((head, excluded))
}

#[test]
fn all_retained_input_groups_share_only_their_original_registered_read_or_archive_roles()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let mut heads = Vec::new();
    let mut excluded = Vec::new();
    for (group, run, kinds) in [
        (
            OutputGroup::Download,
            "FASTQ",
            vec![ArtifactKind::FastqR1, ArtifactKind::FastqR2],
        ),
        (OutputGroup::Download, "ARCHIVE", vec![ArtifactKind::Sra]),
        (
            OutputGroup::Extract,
            "EXTRACTED",
            vec![ArtifactKind::FastqR1, ArtifactKind::FastqR2],
        ),
        (
            OutputGroup::Preprocess,
            "TRIMMED",
            vec![ArtifactKind::FastqTrimmedR1, ArtifactKind::FastqTrimmedR2],
        ),
    ] {
        let (head, private) = publish_input(&db, group, run, &kinds)?;
        heads.push(head);
        excluded.extend(private);
    }
    let original = frozen(&db)?;
    let original_heads = db.generation_heads()?;
    let excluded = excluded
        .into_iter()
        .map(|path| {
            let m = path.metadata()?;
            Ok((path.clone(), fs::read(path)?, (m.dev(), m.ino())))
        })
        .collect::<Result<Vec<_>>>()?;
    let policy = resources(root.path());
    let shared = root.path().join("store");
    let preview = db.migrate_retained_views(&shared, &[], false, &policy, &|| Ok(()))?;
    assert_eq!(preview.report().entries.len(), 7);
    assert!(preview.report().skipped_files.is_empty());
    assert!(!shared.exists());
    drop(preview);
    let applied = db.migrate_retained_views(&shared, &[], true, &policy, &|| Ok(()))?;
    assert_eq!(applied.report().entries.len(), 7);
    let mut identities = std::collections::BTreeMap::new();
    for entry in &applied.report().entries {
        assert!(entry.role == "SRA" || entry.role.starts_with("FASTQ_"));
        let local = Path::new(&entry.path).metadata()?;
        let global = entry.shared_path.metadata()?;
        assert!(local.permissions().readonly() && global.permissions().readonly());
        assert_eq!((local.nlink(), global.nlink()), (1, 1));
        assert_ne!((local.dev(), local.ino()), (global.dev(), global.ino()));
        assert_eq!(fs::read(&entry.path)?, fs::read(&entry.shared_path)?);
        identities.insert(entry.path.clone(), (local.dev(), local.ino()));
    }
    drop(applied);
    let repeated = db.migrate_retained_views(&shared, &[], true, &policy, &|| Ok(()))?;
    assert!(
        repeated
            .report()
            .entries
            .iter()
            .all(|e| e.action == "already_shared")
    );
    for (path, identity) in identities {
        let m = fs::metadata(path)?;
        assert_eq!((m.dev(), m.ino()), identity);
    }
    drop(repeated);
    for (path, bytes, identity) in excluded {
        let m = path.metadata()?;
        assert_eq!((m.dev(), m.ino()), identity);
        assert_eq!(fs::read(path)?, bytes);
    }
    assert_eq!(frozen(&db)?, original);
    assert_eq!(db.generation_heads()?, original_heads);
    for head in heads {
        assert!(db.verify_generation_head(&head)?);
    }
    let store = SharedStore::open(&shared)?;
    assert_eq!(
        store.status()?.len(),
        2,
        "six identical reads share one blob with distinct owners"
    );
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 7);
    let gc = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(gc.errors.is_empty());
    assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
    assert_eq!(frozen(&db)?, original);
    Ok(())
}
