//! Failure boundaries use real child processes so locks are released by death.
use super::*;
use crate::test_support::{run_record, write_artifact};
#[cfg(unix)]
use crate::{
    Fence, LibraryLayout, RunRecord, RunState,
    generations::{
        GenerationHead,
        tests::{begin_run_generation, commit_fixture, maintenance_fixture},
    },
};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};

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
    let mut options = options(false);
    options.trash_days = 0;
    let mut report = FileCleanupReport::new(false, None);
    let planned = db.plan_file_trash(&options, &mut report)?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    Ok(planned)
}

#[cfg(unix)]
#[test]
fn move_verification_requires_both_names_to_keep_the_authenticated_inode() -> Result<()> {
    let (_root, db, _, _) = setup()?;
    let values = prepare(&db)?;
    let value = &values[0];
    let from = db.original_file_path(value, false)?;
    let to = db.file_trash_path(&value.trash_id, true)?;
    let bytes = fs::read(&from)?;
    fs::hard_link(&from, &to)?;
    db.verify_moved_pair(&from, &to, value, true)?;

    fs::remove_file(&from)?;
    fs::write(&from, &bytes)?;
    let error = db.verify_moved_pair(&from, &to, value, true).unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read(from)?, bytes);
    assert_eq!(fs::read(to)?, bytes);
    Ok(())
}

#[cfg(unix)]
#[test]
fn a_move_to_the_trash_keeps_the_known_digest() -> Result<()> {
    use crate::manifest::remembered_digest as known;
    let (_root, db, _, _) = setup()?;
    let values = prepare(&db)?;
    let value = &values[0];
    let from = db.original_file_path(value, false)?;
    // Once the time stamps have settled, the first check makes the digest known.
    std::thread::sleep(std::time::Duration::from_millis(80));
    db.verify_trash_file(&from, value)?;
    if known(&from).is_none() {
        return Ok(()); // This filesystem cannot show later changes.
    }
    db.move_cleanup_file(value, false)?;
    let to = db.file_trash_path(&value.trash_id, false)?;
    assert!(!from.exists());
    assert_eq!(known(&to).as_deref(), Some(value.source.checksum.as_str()));

    // Other bytes of the same length are still noticed.
    let mut bytes = fs::read(&to)?;
    bytes[0] ^= 1;
    let mut permissions = fs::metadata(&to)?.permissions();
    std::os::unix::fs::PermissionsExt::set_mode(&mut permissions, 0o600);
    fs::set_permissions(&to, permissions)?;
    fs::write(&to, bytes)?;
    assert_eq!(known(&to), None);
    assert!(db.verify_trash_file(&to, value).is_err());
    Ok(())
}

#[test]
fn cleanup_copy_authenticates_the_consumed_bytes_and_replaces_partial_staging() -> Result<()> {
    let (_root, db, _, _) = setup()?;
    let values = prepare(&db)?;
    let value = &values[0];
    let from = db.original_file_path(value, false)?;
    let to = db.file_trash_path(&value.trash_id, true)?;
    let staging = db.copy_staging_path(value, false)?;
    let bytes = fs::read(&from)?;
    fs::write(&staging, b"partial copy from a previous attempt")?;
    db.copy_cleanup_file(&from, &staging, value)?;
    assert_eq!(fs::read(&staging)?, bytes);

    crate::generations::tests::make_payload_writable(&from)?;
    for changed in [vec![0; bytes.len()], vec![0; bytes.len() + 1]] {
        fs::write(&from, &changed)?;
        let error = db.copy_cleanup_file(&from, &staging, value).unwrap_err();
        assert_eq!(
            crate::error::condition(&error),
            Some(Condition::InputChanged)
        );
        assert!(!to.exists());
        assert_eq!(fs::read(&from)?, changed);
    }
    Ok(())
}

#[test]
fn corrupt_installed_copy_keeps_the_original_during_cleanup_recovery() -> Result<()> {
    let (_root, db, _, _) = setup()?;
    let (_lock, db) = maintenance_fixture(&db)?;
    let values = prepare(&db)?;
    db.mark_file_trash(&values)?;
    let value = &values[0];
    let from = db.original_file_path(value, false)?;
    let to = db.file_trash_path(&value.trash_id, true)?;
    let bytes = fs::read(&from)?;
    fs::write(&to, vec![0; bytes.len()])?;

    let error = db
        .recover_file_trash(ReceiptScope::All)
        .err()
        .context("corrupt copy was accepted")?;
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read(from)?, bytes);
    let rows = db.file_trash_rows(ReceiptScope::All)?;
    let row = rows
        .iter()
        .find(|row| row.descriptor.trash_id == value.trash_id);
    assert_eq!(row.map(|row| row.state.as_str()), Some("MOVING"));
    Ok(())
}

#[test]
fn files_of_a_counted_run_are_deleted_while_others_are_in_work() -> Result<()> {
    let (_root, db, producer, _counts) = setup()?;
    db.upsert_run(&run_record(&db, "RUN2", RunState::Resolved))?;
    let ready = [RunState::Resolved, RunState::QuantDone];
    let job = |run| {
        crate::jobs::JobLease::try_acquire(&db, crate::jobs::JobStage::Download, Some(run), &ready)
    };
    let _other = job("RUN2")?.context("a job of another run")?;
    let _reader = super::super::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    let mut options = FileCleanupOptions {
        run: Some("RUN1".into()),
        trash_days: 0,
        ..options(true)
    };
    assert!(db.cleanup_files(options.clone())?.busy);
    let own = job("RUN1")?.context("a job of this run")?;
    assert!(db.cleanup_idle_run(&options)?.busy);
    drop(own);
    db.set_run_state("RUN1", RunState::QuantDone, None)?;
    let files = || -> Result<usize> {
        let payload = fs::read_dir(&producer.payload_path)?;
        Ok(payload
            .flatten()
            .filter(|file| file.path().extension().is_some_and(|name| name == "fastq"))
            .count())
    };
    assert_eq!(files()?, 2);
    for purge in [false, true] {
        options.purge_expired = purge;
        let report = crate::test_support::retry_while_busy(
            || db.cleanup_idle_run(&options),
            |report| report.busy,
        )?;
        assert!(report.errors.is_empty(), "{:?}", report.errors);
    }
    assert_eq!(files()?, 0);
    let rows = db.file_trash_rows(ReceiptScope::All)?;
    assert!(rows.len() == 2 && rows.iter().all(|row| row.state == "PURGED"));
    Ok(())
}

#[test]
fn pins_ownership_and_damaged_members_hold_complete_paired_groups() -> Result<()> {
    let (_root, db, producer, counts) = setup()?;
    let pin = super::super::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    assert!(db.cleanup_files(options(true))?.busy);
    drop(pin);
    let manifest = counts.payload_path.join("rnaa_quant_manifest.json");
    let bytes = fs::read(&manifest)?;
    crate::generations::tests::make_payload_writable(&manifest)?;
    fs::write(&manifest, vec![b'X'; bytes.len()])?;
    let report = cleanup_when_idle(&db, options(true))?;
    assert_eq!(report.entries.len(), 2);
    assert!(report.entries.iter().all(|entry| entry.action == "held"));
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
    fs::write(manifest, bytes)?;
    let registry = db.committed_registry(&producer.generation_id)?;
    let mut wrong_registry = registry.clone();
    wrong_registry
        .iter_mut()
        .find(|record| record.kind == ArtifactKind::FastqR2)
        .unwrap()
        .kind = ArtifactKind::Manifest;
    let set_registry = |records: &[ArtifactRecord]| {
        db.write(|conn| {
            conn.execute(
                "UPDATE artifact_generations SET artifacts_json=?1 WHERE generation_id=?2",
                params![serde_json::to_string(records)?, producer.generation_id],
            )?;
            Ok(())
        })
    };
    set_registry(&wrong_registry)?;
    let report = cleanup_when_idle(&db, options(true))?;
    assert!(
        report
            .errors
            .iter()
            .any(|error| error.contains("producer kind or registration changed"))
    );
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
    set_registry(&registry)?;
    let path = producer.payload_path.join("R2.fastq");
    crate::generations::tests::make_payload_writable(&path)?;
    fs::write(&path, "changed")?;
    let report = cleanup_when_idle(&db, options(true))?;
    assert!(!report.errors.is_empty());
    assert!(producer.payload_path.join("R1.fastq").exists());
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
    fs::write(&path, "R2.fastq")?;
    let mate = db
        .list_artifacts_for_run(Some("RUN1"))?
        .into_iter()
        .find(|row| row.kind == ArtifactKind::FastqR2)
        .unwrap();
    let mut md5_only = mate.clone();
    md5_only.checksum_type = "md5".into();
    md5_only.checksum = crate::util::file_checksum::<crate::util::Md5>(&path)?;
    db.record_artifact(&md5_only)?;
    let report = cleanup_when_idle(&db, options(true))?;
    assert!(report.errors.iter().any(|error| error.contains("SHA-256")));
    assert!(path.is_file() && db.file_trash_rows(ReceiptScope::All)?.is_empty());
    db.delete_artifact(&mate.path)?;
    assert!(!cleanup_when_idle(&db, options(true))?.errors.is_empty());
    assert!(producer.payload_path.join("R1.fastq").exists());
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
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
    assert!(!cleanup_when_idle(&db, options(true))?.errors.is_empty());
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
    fs::remove_file(alias)?;
    assert!(cleanup_when_idle(&db, options(true))?.errors.is_empty());
    assert!(db.verify_generation_head(&producer)?);
    Ok(())
}

#[test]
fn restorable_inputs_pin_old_count_proofs_and_generation_gc_preserves_purged_absence_evidence()
-> Result<()> {
    let (_root, db, producer, counts) = setup()?;
    let assert_reachable = || -> Result<()> {
        let options = super::super::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        };
        let preview = crate::test_support::retry_while_busy(
            || db.generation_gc(options),
            |report| report.busy,
        )?;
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
        .file_trash_rows(ReceiptScope::All)?
        .into_iter()
        .last()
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
    let rows = db.file_trash_rows(ReceiptScope::All)?;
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
        db.file_trash_rows(ReceiptScope::All)?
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
    let report = cleanup_when_idle(&db, opts.clone())?;
    assert!(!report.errors.is_empty());
    assert!(path.exists());
    assert!(db.file_trash_rows(ReceiptScope::All)?.is_empty());
    db.delete_artifact(&external_record.path)?;
    assert!(cleanup_when_idle(&db, opts)?.errors.is_empty());
    assert!(!path.exists());
    assert!(db.verify_generation_head(&producer)?);
    assert!(!db.verify_present_generation_output(&producer, &archive, &Fence::never())?);
    assert!(db.verify_generation_head(&counts)?);
    let id = db.file_trash_rows(ReceiptScope::All)?[0]
        .descriptor
        .trash_id
        .clone();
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
    let (_lock, db) = maintenance_fixture(&db)?;
    let phase = std::env::var("RNAA_FILE_TRASH_TEST_PHASE")?;
    if phase.starts_with("trash") {
        let values = prepare(&db)?;
        db.mark_file_trash(&values)?;
        if phase == "trash_moved" {
            db.move_cleanup_file(&values[0], false)?;
        }
        if matches!(phase.as_str(), "trash_linked" | "trash_copied") {
            let target = db.file_trash_path(&values[0].trash_id, true)?;
            if phase == "trash_linked" {
                fs::hard_link(&values[0].canonical_source, &target)?;
            } else {
                fs::copy(&values[0].canonical_source, &target)?;
                std::fs::File::open(target)?.sync_all()?;
            }
        }
        if phase == "trash_partial_copy" {
            db.file_trash_path(&values[0].trash_id, true)?;
            fs::write(db.copy_staging_path(&values[0], false)?, "incomplete copy")?;
        }
    } else {
        let rows = db.file_trash_rows(ReceiptScope::All)?;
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
        "trash_linked",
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
        let rows = db.file_trash_rows(ReceiptScope::All)?;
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
