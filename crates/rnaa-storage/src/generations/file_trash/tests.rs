//! Failure boundaries use real child processes so locks are released by death.
use super::*;
use crate::test_support::{run_record, write_artifact};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};
#[cfg(unix)]
mod shared;
use crate::{
    Fence, LibraryLayout, RunRecord, RunState,
    generations::{
        GenerationHead,
        tests::{begin_run_generation, commit_fixture},
    },
};

fn options(apply: bool) -> FileCleanupOptions {
    FileCleanupOptions {
        mode: CleanupMode::Fastq,
        run: None,
        apply,
        purge_expired: false,
        trash_days: 7,
        expected_policy: None,
    }
}

fn cleanup_when_idle(db: &Database, options: FileCleanupOptions) -> Result<FileCleanupReport> {
    crate::test_support::retry_while_busy(
        || db.cleanup_files(options.clone()),
        |report| report.busy,
    )
}
fn publish_counts(
    db: &Database,
    inputs: &[ManifestArtifact],
    value: &str,
) -> Result<GenerationHead> {
    let request = "a".repeat(64);
    let (lease, generation) = begin_run_generation(
        db,
        OutputGroup::Quant,
        &[RunState::Verified, RunState::QuantDone],
        &request,
    )?;
    let path = generation
        .head()
        .payload_path
        .join("rnaa_quant_manifest.json");
    let record = write_artifact(db, ArtifactKind::Manifest, &path, Some("RUN1"), value)?;
    Ok(
        commit_fixture((lease, generation, vec![record]), inputs, &request, |db| {
            db.set_run_state("RUN1", RunState::QuantDone, None)
        })?
        .0,
    )
}

fn publish_download<'a>(
    db: &Database,
    states: (RunState, RunState),
    request: &str,
    files: impl IntoIterator<Item = (ArtifactKind, &'a str, &'a str)>,
) -> Result<(GenerationHead, Vec<ManifestArtifact>)> {
    let (lease, generation) =
        begin_run_generation(db, OutputGroup::Download, &[states.0], request)?;
    let records = files
        .into_iter()
        .map(|(kind, name, value)| {
            let path = generation.head().payload_path.join(name);
            write_artifact(db, kind, &path, Some("RUN1"), value)
        })
        .collect::<Result<Vec<_>>>()?;
    let (head, records) = commit_fixture((lease, generation, records), &[], request, |db| {
        db.set_run_state("RUN1", states.1, None)
    })?;
    Ok((head, records.iter().map(ManifestArtifact::from).collect()))
}

fn setup() -> Result<(tempfile::TempDir, Database, GenerationHead, GenerationHead)> {
    let (root, db) = crate::generations::tests::setup()?;
    db.upsert_run(&RunRecord {
        library_layout: LibraryLayout::Paired,
        ..run_record(&db, "RUN1", RunState::Verified)
    })?;
    let (producer, inputs) = publish_download(
        &db,
        (RunState::Verified, RunState::Verified),
        &"b".repeat(64),
        [
            (ArtifactKind::FastqR1, "R1.fastq", "R1.fastq"),
            (ArtifactKind::FastqR2, "R2.fastq", "R2.fastq"),
        ],
    )?;
    let counts = publish_counts(&db, &inputs, "first")?;
    Ok((root, db, producer, counts))
}

fn prepare(db: &Database) -> Result<Vec<Descriptor>> {
    let records = db.list_artifacts_for_run(Some("RUN1"))?;
    let multiplicity = records
        .iter()
        .map(|record| (record.path.clone(), 1))
        .collect();
    let operation = uuid::Uuid::new_v4().to_string();
    records
        .iter()
        .filter(|record| fastq(record.kind))
        .map(|record| {
            db.prepare_trash_descriptor(record, &operation, CleanupMode::Fastq, 0, &multiplicity)
        })
        .collect()
}

#[test]
fn pins_ownership_and_damaged_members_hold_complete_paired_groups() -> Result<()> {
    let (_root, db, producer, _) = setup()?;
    let pin = super::super::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    assert!(db.cleanup_files(options(true))?.busy);
    drop(pin);
    let path = producer.payload_path.join("R2.fastq");
    crate::generations::tests::make_payload_writable(&path)?;
    fs::write(&path, "changed")?;
    let report = db.cleanup_files(options(true))?;
    assert!(!report.errors.is_empty());
    assert!(producer.payload_path.join("R1.fastq").exists());
    assert!(db.file_trash_rows()?.is_empty());
    fs::write(&path, "R2.fastq")?;
    let mate = db
        .list_artifacts_for_run(Some("RUN1"))?
        .into_iter()
        .find(|row| row.kind == ArtifactKind::FastqR2)
        .unwrap();
    let mut md5_only = mate.clone();
    md5_only.checksum_type = "md5".into();
    md5_only.checksum = crate::util::compute_md5(&path)?;
    db.record_artifact(&md5_only)?;
    let report = db.cleanup_files(options(true))?;
    assert!(report.errors.iter().any(|error| error.contains("SHA-256")));
    assert!(path.is_file() && db.file_trash_rows()?.is_empty());
    db.delete_artifact(&mate.path)?;
    assert!(!db.cleanup_files(options(true))?.errors.is_empty());
    assert!(producer.payload_path.join("R1.fastq").exists());
    assert!(db.file_trash_rows()?.is_empty());
    db.record_artifact(&mate)?;
    let alias = producer
        .payload_path
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .join("hardlink.fastq");
    fs::hard_link(&path, &alias)?;
    assert!(!db.cleanup_files(options(true))?.errors.is_empty());
    assert!(db.file_trash_rows()?.is_empty());
    fs::remove_file(alias)?;
    assert!(db.cleanup_files(options(true))?.errors.is_empty());
    assert!(db.verify_generation_head(&producer)?);
    Ok(())
}

#[test]
fn restorable_inputs_pin_old_count_proofs_and_generation_gc_preserves_purged_absence_evidence()
-> Result<()> {
    let (_root, db, producer, counts) = setup()?;
    let assert_reachable = || -> Result<()> {
        let preview = db.generation_gc(super::super::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })?;
        let entry = preview
            .entries
            .iter()
            .find(|row| row.generation_id == counts.generation_id)
            .context("count proof missing from cleanup preview")?;
        assert_eq!(entry.action, "held_reachable");
        Ok(())
    };
    let mut opts = options(true);
    opts.trash_days = 0;
    cleanup_when_idle(&db, opts)?;
    publish_counts(&db, &[], "replacement independent counts")?;
    assert_reachable()?;
    let mut opts = options(true);
    opts.mode = CleanupMode::None;
    opts.purge_expired = true;
    cleanup_when_idle(&db, opts)?;
    assert!(db.verify_generation_head(&producer)?);
    assert!(!db.can_restore_run_inputs("RUN1", CleanupMode::Fastq)?);
    assert_reachable()
}

#[test]
fn changed_receipt_or_payload_never_authorizes_purge() -> Result<()> {
    let (_root, db, _, _) = setup()?;
    let mut opts = options(true);
    opts.trash_days = 0;
    let report = cleanup_when_idle(&db, opts)?;
    assert!(report.errors.is_empty(), "{report:?}");
    let row = db
        .file_trash_rows()?
        .into_iter()
        .next()
        .context("cleanup did not record trash")?;
    let path = db.file_trash_path(&row.descriptor.trash_id, false)?;
    let original = fs::read(&path)?;
    crate::generations::tests::make_payload_writable(&path)?;
    fs::write(&path, "corruption")?;
    let mut opts = options(true);
    opts.mode = CleanupMode::None;
    opts.purge_expired = true;
    let error = cleanup_when_idle(&db, opts.clone()).unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read(&path)?, b"corruption");
    fs::write(&path, original)?;
    let witness = db.file_receipt_path(&row.descriptor.trash_id, false)?;
    fs::write(witness, b"{}")?;
    let error = cleanup_when_idle(&db, opts).unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert!(path.exists());
    Ok(())
}

#[test]
fn existing_deadlines_survive_later_options_and_pending_recovery_does_not_select_new_files()
-> Result<()> {
    let (_root, db, producer, _) = setup()?;
    let initial = cleanup_when_idle(&db, options(true))?;
    assert!(
        !initial.busy && initial.errors.is_empty(),
        "initial cleanup failed: {initial:?}"
    );
    let mut opts = options(true);
    opts.mode = CleanupMode::None;
    opts.trash_days = 0;
    opts.purge_expired = true;
    let later = cleanup_when_idle(&db, opts)?;
    assert!(
        !later.busy && later.errors.is_empty(),
        "subsequent cleanup failed: {later:?}"
    );
    let rows = db.file_trash_rows()?;
    assert_eq!(
        rows.len(),
        2,
        "unexpected trash rows after {initial:?}; {later:?}"
    );
    assert!(rows.iter().all(|row| row.state == "TRASHED"));
    db.restore_file_trash(&rows[0].descriptor.trash_id)?;
    assert!(db.recover_input_cleanup()?);
    assert!(producer.payload_path.join("R1.fastq").exists());
    assert!(
        db.file_trash_rows()?
            .iter()
            .all(|row| row.state == "RESTORED")
    );
    Ok(())
}

#[test]
fn managed_archive_absence_requires_count_proof_and_external_archives_hold_the_run_group()
-> Result<()> {
    let (_root, db, _, counts) = setup()?;
    let (producer, _) = publish_download(
        &db,
        (RunState::QuantDone, RunState::QuantDone),
        &"c".repeat(64),
        [(ArtifactKind::Sra, "reads.sra", "archive")],
    )?;
    let path = producer.payload_path.join("reads.sra");
    let archive = ManifestArtifact::snapshot("SRA", &path)?;
    assert!(db.verify_present_generation_output(&producer, &archive, &Fence::never())?);
    let external = tempfile::NamedTempFile::new()?;
    let external_record = write_artifact(
        &db,
        ArtifactKind::Sra,
        external.path(),
        Some("RUN1"),
        b"external archive",
    )?;
    db.record_artifact(&external_record)?;
    let mut opts = options(true);
    opts.mode = CleanupMode::Sra;
    let report = db.cleanup_files(opts.clone())?;
    assert!(!report.errors.is_empty());
    assert!(path.exists());
    assert!(db.file_trash_rows()?.is_empty());
    db.delete_artifact(&external_record.path)?;
    assert!(db.cleanup_files(opts)?.errors.is_empty());
    assert!(!path.exists());
    assert!(db.verify_generation_head(&producer)?);
    assert!(!db.verify_present_generation_output(&producer, &archive, &Fence::never())?);
    assert!(db.verify_generation_head(&counts)?);
    let id = db.file_trash_rows()?[0].descriptor.trash_id.clone();
    db.restore_file_trash(&id)?;
    assert!(db.verify_present_generation_output(&producer, &archive, &Fence::never())?);
    assert_eq!(fs::read(path)?, b"archive");
    assert_eq!(fs::read(external.path())?, b"external archive");
    Ok(())
}

#[test]
fn crash_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_FILE_TRASH_TEST_ROOT") else {
        return Ok(());
    };
    let db = Database::open(Path::new(&root))?;
    let started = std::time::Instant::now();
    let _lock = loop {
        if let Some(lock) = super::super::pins::maintenance_lock(&db)? {
            break lock;
        }
        // A concurrent test can briefly inherit a lock between fork and exec.
        anyhow::ensure!(
            started.elapsed() < std::time::Duration::from_secs(5),
            "test maintenance lock remained busy"
        );
        rnaa_runtime::test_wait::poll();
    };
    let mut db = db;
    db.generation_maintenance = true;
    let phase = std::env::var("RNAA_FILE_TRASH_TEST_PHASE")?;
    if phase.starts_with("trash") {
        let values = prepare(&db)?;
        db.mark_file_trash(&values)?;
        if phase == "trash_moved" {
            db.move_cleanup_file(&values[0], false)?;
        }
        if phase == "trash_copied" {
            let target = db.file_trash_path(&values[0].trash_id, true)?;
            fs::copy(&values[0].canonical_source, &target)?;
            std::fs::File::open(target)?.sync_all()?;
        }
        if phase == "trash_partial_copy" {
            db.file_trash_path(&values[0].trash_id, true)?;
            fs::write(db.copy_staging_path(&values[0], false)?, "incomplete copy")?;
        }
    } else {
        let rows = db.file_trash_rows()?;
        if phase == "restore_moved" || phase == "restore_partial_copy" {
            db.write(|conn| {
                conn.execute("UPDATE file_trash SET state='RESTORING'", [])?;
                Ok(())
            })?;
            if phase == "restore_moved" {
                db.move_cleanup_file(&rows[0].descriptor, true)?;
            } else {
                fs::write(
                    db.copy_staging_path(&rows[0].descriptor, true)?,
                    "incomplete copy",
                )?;
            }
        } else if phase == "purge_unlinked" {
            db.mark_file_transition(rows.iter(), false)?;
            fs::remove_file(db.file_trash_path(&rows[0].descriptor.trash_id, false)?)?;
        } else {
            bail!("unknown file cleanup crash phase");
        }
    }
    park_ready(&phase)
}

#[test]
fn killed_collectors_resume_partial_paired_moves_restores_copies_and_unlinks() -> Result<()> {
    for phase in [
        "trash",
        "trash_moved",
        "trash_copied",
        "trash_partial_copy",
        "restore_moved",
        "restore_partial_copy",
        "purge_unlinked",
    ] {
        let (root, db, producer, counts) = setup()?;
        if matches!(
            phase,
            "restore_moved" | "restore_partial_copy" | "purge_unlinked"
        ) {
            let mut opts = options(true);
            opts.trash_days = 0;
            let report = cleanup_when_idle(&db, opts)?;
            assert!(report.errors.is_empty(), "{phase}: {:?}", report.errors);
        }
        let (mut child, reached) = spawn_logged(
            root.path(),
            "generations::file_trash::tests::crash_worker",
            |command| {
                command
                    .env("RNAA_FILE_TRASH_TEST_ROOT", root.path())
                    .env("RNAA_FILE_TRASH_TEST_PHASE", phase);
            },
        )?;
        assert_eq!(reached, phase);
        assert!(db.cleanup_files(options(false))?.busy);
        child.terminate()?;
        let mut opts = options(true);
        opts.mode = CleanupMode::None;
        let report = cleanup_when_idle(&db, opts)?;
        assert!(report.errors.is_empty(), "{phase}: {:?}", report.errors);
        let rows = db.file_trash_rows()?;
        let expected = match phase {
            "restore_moved" | "restore_partial_copy" => "RESTORED",
            "purge_unlinked" => "PURGED",
            _ => "TRASHED",
        };
        assert_eq!(rows.len(), 2, "{phase}");
        assert_eq!(report.entries.len(), 2, "{phase}");
        assert!(rows.iter().all(|row| row.state == expected), "{phase}");
        assert!(
            report.entries.iter().all(|entry| entry.state == expected),
            "{phase}: {report:?}"
        );
        assert!(db.verify_generation_head(&producer)?);
        assert!(db.verify_generation_head(&counts)?);
        if phase == "restore_moved" {
            assert_eq!(
                db.list_artifacts_for_run(Some("RUN1"))?
                    .iter()
                    .filter(|row| fastq(row.kind))
                    .count(),
                2
            );
        }
    }
    Ok(())
}
