//! Typed byte-ownership fixtures, not a claim of native SRA decoding or trimming.
use super::{
    assert_owned_blobs_survive, private_files, support::*, verified_views, verify_reused_views,
};
use rnaa_storage::{LibraryLayout, RunRecord};

const READS: &[u8] = b"@read\nACGT\n+\nIIII\n";

fn publish_input(
    db: &Database,
    group: OutputGroup,
    run: &str,
    kinds: &[ArtifactKind],
) -> Result<(GenerationHead, Vec<PathBuf>)> {
    db.upsert_run(&RunRecord::new(
        db.project_id(),
        "fixture",
        run,
        LibraryLayout::Paired,
        RunState::Verified,
    ))?;
    let lease = JobLease::try_acquire(
        db,
        group.as_str().parse().unwrap(),
        Some(run),
        &[RunState::Verified],
    )?
    .unwrap();
    let excluded = [
        ArtifactKind::Manifest,
        ArtifactKind::PreprocessReport,
        // A valid scientific type for another group must not be promoted.
        ArtifactKind::Counts,
    ];
    let files = kinds
        .iter()
        .copied()
        .chain(excluded)
        .map(|kind| {
            let bytes = if kind == ArtifactKind::Sra {
                b"protocol-only archive"
            } else {
                READS
            };
            (Some(kind), PathBuf::from(kind.as_str()), bytes)
        })
        .chain([(None, "unregistered.fastq".into(), READS)]);
    let head = publish_files(lease, group, files, Some((run, RunState::Verified)))?;
    let excluded = excluded
        .into_iter()
        .map(ArtifactKind::as_str)
        .chain(["unregistered.fastq"])
        .map(|name| head.payload_path.join(name))
        .collect();
    Ok((head, excluded))
}

#[test]
fn all_retained_input_groups_share_only_their_original_registered_read_or_archive_roles()
-> Result<()> {
    let (root, db) = temporary_project()?;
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
    let private = private_files(&excluded)?;
    let shared = root.path().join("store");
    let preview = migrate(&db, &shared, &[], false)?;
    assert_eq!(preview.report().entries.len(), 7);
    assert!(preview.report().skipped_files.is_empty());
    assert!(!shared.exists());
    drop(preview);
    let applied = migrate(&db, &shared, &[], true)?;
    assert_eq!(applied.report().entries.len(), 7);
    for entry in &applied.report().entries {
        assert!(entry.role == "SRA" || entry.role.starts_with("FASTQ_"));
    }
    let identities = verified_views(applied.report())?;
    drop(applied);
    let repeated = migrate(&db, &shared, &[], true)?;
    verify_reused_views(repeated.report(), identities)?;
    drop(repeated);
    assert_eq!(private_files(&excluded)?, private);
    assert_eq!(frozen(&db)?, original);
    assert_eq!(db.generation_heads()?, original_heads);
    for head in heads {
        assert!(db.verify_generation_head(&head)?);
    }
    let store = SharedStore::open(&shared)?;
    let status = store.status()?;
    assert_eq!(
        status.len(),
        2,
        "six identical reads share one blob with distinct owners"
    );
    assert_eq!(status.iter().map(|b| b.owners).sum::<u64>(), 7);
    assert_owned_blobs_survive(&store, PURGE_BLOBS)?;
    assert_eq!(frozen(&db)?, original);
    Ok(())
}
