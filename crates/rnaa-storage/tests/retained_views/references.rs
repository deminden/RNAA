//! Original typed byte-ownership fixtures, separate from native index qualification.
use super::{
    assert_owned_blobs_survive, private_files, support::*, verified_views, verify_reused_views,
};

fn publish_reference(db: &Database) -> Result<GenerationHead> {
    let lease = JobLease::try_acquire_reference(db, "reference-fixture")?.unwrap();
    let directory = Path::new("refs");
    let files = [
        (ArtifactKind::ReferenceCdna, "transcriptome.fa"),
        (ArtifactKind::ReferenceGtf, "annotations.gtf"),
        (ArtifactKind::ReferenceIndex, "kallisto.index"),
        (ArtifactKind::ReferenceTx2Gene, "tx2gene.tsv"),
        (ArtifactKind::ReferenceGeneAnnotation, "gene_annotation.tsv"),
        (ArtifactKind::Manifest, "manifest.json"),
    ]
    .into_iter()
    .map(|(kind, name)| (Some(kind), directory.join(name), name.as_bytes()))
    .chain([(
        None,
        directory.join("unregistered.fasta"),
        b"sealed ownership is not an inferred scientific role" as &[u8],
    )]);
    publish_files(lease, OutputGroup::Refs, files, None)
}

#[test]
fn retained_reference_views_cover_exact_typed_payloads_without_promoting_metadata_or_unregistered_files()
-> Result<()> {
    let (root, db) = temporary_project()?;
    let head = publish_reference(&db)?;
    let directory = head.payload_path.join("refs");
    let unregistered = directory.join("unregistered.fasta");
    let original = frozen(&db)?;
    let excluded = [directory.join("manifest.json"), unregistered];
    let private = private_files(&excluded)?;
    let store = root.path().join("store");
    let selected = [head.generation_id.clone()];
    let preview = migrate(&db, &store, &selected, false)?;
    assert_eq!(preview.report().entries.len(), 5);
    assert!(!store.exists());
    drop(preview);
    let migrated = migrate(&db, &store, &selected, true)?;
    assert_eq!(migrated.report().entries.len(), 5);
    for entry in &migrated.report().entries {
        assert!(entry.role.starts_with("REFERENCE_"));
    }
    let identities = verified_views(migrated.report())?;
    drop(migrated);
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&head)?);
    assert_eq!(private_files(&excluded)?, private);
    let repeated = migrate(&db, &store, &selected, true)?;
    verify_reused_views(repeated.report(), identities)?;
    drop(repeated);
    let store = SharedStore::open(&store)?;
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 5);
    assert_owned_blobs_survive(&store, PURGE_BLOBS)?;
    assert_eq!(frozen(&db)?, original);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn retired_reference_views_keep_every_owner_through_restore_until_verified_purge() -> Result<()> {
    let (root, db) = temporary_project()?;
    let old = publish_reference(&db)?;
    let current = publish_reference(&db)?;
    super::history::verify_retained_history(&db, root.path(), old, current, &[1; 5])
}
