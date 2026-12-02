use super::*;
use crate::error::{Condition, condition};
use std::sync::atomic::{AtomicUsize, Ordering};

fn assert_unsealed(generation: &Generation) {
    assert!(generation.seal.is_none());
    assert!(
        !generation
            .head
            .payload_path
            .parent()
            .unwrap()
            .join("seal.json")
            .exists()
    );
}

#[test]
fn publication_rejects_changed_prepared_bytes_during_sealing() -> Result<()> {
    use crate::{fingerprint::StageRequest, jobs::lifecycle::Publication};

    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let request = StageRequest::new("deseq2", 1, serde_json::json!({"test": "prepared bytes"}));
    let mut lease = fixture_lease(&db, JobStage::Deseq2, None, &[], &request.digest()?)?;
    let mut generation = Generation::begin(&lease.database(), OutputGroup::De)?;
    let file = generation.head.payload_path.join("counts.tsv");
    let record = write_artifact(&db, ArtifactKind::Counts, &file, None, b"abc")?;
    fs::write(&file, b"xyz")?;
    let error = Publication::new(&mut generation, &request, &[])
        .commit::<()>(
            &[record],
            &Fence::never(),
            |_| panic!("changed prepared payload was sealed"),
            |_, _| Ok(()),
        )
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_unsealed(&generation);
    assert_head(&db, &first, "old")?;
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn copied_input_rewrites_are_rejected_at_sealing_and_commit() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    for sealed in [false, true] {
        let (mut lease, mut generation, records) = preparing(&db, "new")?;
        let path = generation.head.payload_path.join("samples.tsv");
        let input = crate::test_support::write_witness("SAMPLESHEET", &path, b"abc")?;
        let required = required(&records);
        let digest = "a".repeat(64);
        let inputs = &[input];
        if sealed {
            generation.seal_with_inputs(&required, &digest, inputs)?;
        }
        let original_mode = fs::metadata(&path)?.permissions();
        make_payload_writable(&path)?;
        fs::write(&path, b"xyz")?;
        fs::set_permissions(&path, original_mode)?;
        let result = if sealed {
            generation.commit(&records, |_| panic!("changed input reached commit"))
        } else {
            generation.seal_with_inputs(&required, &digest, inputs)
        };
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        if !sealed {
            assert_unsealed(&generation);
        }
        assert_head(&db, &first, "old")?;
        drop(generation);
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

#[test]
fn fresh_archive_verifies_after_the_currency_callback_and_seals_atomically() -> Result<()> {
    use crate::{fingerprint::StageRequest, jobs::lifecycle::Publication};

    let (root, db) = setup()?;
    let (lease, mut old, records) = preparing_run(&db, "old", OutputGroup::Download)?;
    old.seal(&required(&records), &"a".repeat(64))?;
    old.commit(&records, |db| {
        db.set_run_state("RUN1", RunState::Verified, None)
    })?;
    lease.finish_and_release(JobOutcome::Succeeded, None)?;

    for mode in ["changed", "private_changed", "input", "rollback", "success"] {
        if !cfg!(unix) && mode == "private_changed" {
            continue;
        }
        let request = StageRequest::new("download", 2, mode);
        let (mut lease, mut generation) = begin_run_generation(
            &db,
            OutputGroup::Download,
            &[RunState::Verified, RunState::DownloadFailed],
            &request.digest()?,
        )?;
        let archive = generation.head().payload_path.join("RUN1.sra");
        let records = [write_artifact(
            &db,
            ArtifactKind::Sra,
            &archive,
            Some("RUN1"),
            b"abc",
        )?];
        let archive_witness = ManifestArtifact::from(&records[0]);
        let reference = (cfg!(unix) && matches!(mode, "private_changed" | "success"))
            .then(|| -> Result<fs::File> {
                let mut file = tempfile::tempfile_in(root.path())?;
                std::io::Write::write_all(&mut file, b"abc")?;
                crate::filesystem::set_read_only(&file, file.metadata()?.permissions())?;
                Ok(file)
            })
            .transpose()?;
        let references = reference
            .as_ref()
            .map(|reference| crate::manifest::ArchiveReference::new(&archive_witness, reference));
        let source = (mode == "input")
            .then(|| {
                crate::test_support::write_witness("SOURCE", &root.path().join("source"), b"abc")
            })
            .transpose()?;
        let id = generation.head().generation_id.clone();
        let state = |db: &Database| -> Result<String> {
            db.read_row(
                "SELECT state FROM artifact_generations WHERE generation_id=?1",
                [&id],
                |row| row.get(0),
            )
        };
        let result = Publication::new(&mut generation, &request, source.as_slice())
            .verify_after_currency()
            .with_archive_references(references.as_slice())
            .commit(
                &records,
                &Fence::never(),
                |_| {
                    assert_eq!(state(&db)?, "BUILDING");
                    if matches!(mode, "changed" | "private_changed") {
                        let permissions = fs::metadata(&archive)?.permissions();
                        make_payload_writable(&archive)?;
                        fs::write(&archive, b"xyz")?;
                        fs::set_permissions(&archive, permissions)?;
                    }
                    if let Some(source) = &source {
                        fs::write(&source.path, b"xyz")?;
                    }
                    Ok(())
                },
                |db, ()| {
                    assert!(
                        !matches!(mode, "changed" | "private_changed" | "input"),
                        "changed files reached catalog publication"
                    );
                    assert_eq!(state(db)?, "COMMITTED");
                    if mode == "rollback" {
                        bail!("injected database failure");
                    }
                    db.set_run_state("RUN1", RunState::ExtractPending, None)
                },
            );
        if mode == "success" {
            result?;
            assert_selected(&db, OutputGroup::Download, "RUN1", generation.head())?;
            assert!(db.verify_generation_head(generation.head())?);
            lease.finish(JobOutcome::Succeeded, None)?;
        } else {
            let error = result.unwrap_err();
            if matches!(mode, "changed" | "private_changed" | "input") {
                assert_eq!(condition(&error), Some(Condition::InputChanged));
                if mode == "private_changed" {
                    assert!(error.to_string().contains("private transfer"));
                }
                assert_unsealed(&generation);
            } else {
                assert!(error.to_string().contains("injected database failure"));
            }
            assert_eq!(state(&db)?, "BUILDING");
            assert_selected(&db, OutputGroup::Download, "RUN1", old.head())?;
            lease.finish(JobOutcome::Failed, None)?;
        }
    }
    Ok(())
}

#[cfg(target_os = "macos")]
#[test]
fn hfs_archive_proof_falls_back_to_sha_after_a_same_length_write() -> Result<()> {
    use crate::{
        fingerprint::StageRequest,
        jobs::lifecycle::Publication,
        manifest::{ArchiveReference, HfsWriteProof},
    };
    use std::os::unix::fs::FileExt;

    let (root, db) = setup()?;
    if crate::filesystem::type_name(root.path()).as_deref() != Some("hfs") {
        return Ok(());
    }
    let (old, _) = publish_run(&db, OutputGroup::Download, "old", &[])?;
    let original = crate::test_support::write_witness(
        ArtifactKind::Sra.as_str(),
        &root.path().join("source.sra"),
        b"abc",
    )?;
    for changed in [true, false] {
        let request = StageRequest::new("download", 2, changed);
        let (mut lease, mut generation) = begin_run_generation(
            &db,
            OutputGroup::Download,
            &[RunState::Verified, RunState::DownloadFailed],
            &request.digest()?,
        )?;
        let archive = generation.head().payload_path.join("RUN1.sra");
        let (writer, proof) = HfsWriteProof::create(&archive, 0o600)?;
        let mut proof = proof.context("journaled HFS+ write proof was unavailable")?;
        proof.write_all(&writer, b"abc")?;
        let peer = fs::OpenOptions::new().write(true).open(&archive)?;
        crate::filesystem::set_read_only(&writer, writer.metadata()?.permissions())?;
        writer.sync_all()?;
        let witness = original.at_path(&archive);
        let records = [ArtifactRecord::local(
            db.project_id(),
            Some("RUN1"),
            ArtifactKind::Sra,
            witness.clone(),
        )];
        let references = [ArchiveReference::from_hfs(&witness, &writer, &proof)];
        let result = Publication::new(&mut generation, &request, &[])
            .verify_after_currency()
            .with_archive_references(&references)
            .commit(
                &records,
                &Fence::never(),
                |_| {
                    assert_eq!(
                        references[0].matches(&witness, &Fence::never())?,
                        Some(true)
                    );
                    peer.write_all_at(b"xyz", 0)?;
                    if !changed {
                        peer.write_all_at(b"abc", 0)?;
                    }
                    assert_eq!(references[0].matches(&witness, &Fence::never())?, None);
                    Ok(())
                },
                |db, ()| {
                    assert!(!changed, "changed bytes reached catalog publication");
                    db.set_run_state("RUN1", RunState::ExtractPending, None)
                },
            );
        if changed {
            assert_eq!(
                condition(&result.unwrap_err()),
                Some(Condition::InputChanged)
            );
            assert_unsealed(&generation);
            assert_selected(&db, OutputGroup::Download, "RUN1", &old)?;
            lease.finish(JobOutcome::Failed, None)?;
        } else {
            result?;
            assert_selected(&db, OutputGroup::Download, "RUN1", generation.head())?;
            lease.finish(JobOutcome::Succeeded, None)?;
        }
    }
    Ok(())
}

#[test]
fn duplicate_outputs_and_changed_catalog_inventory_preserve_the_previous_head() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let mut duplicates = records.clone();
    duplicates.push(records[0].clone());
    let error = generation
        .commit::<()>(&duplicates, |_| {
            panic!("duplicate outputs reached catalog publication")
        })
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_head(&db, &first, "old")?;

    let inventory: String = db.read_row(
        "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
        [&generation.head.generation_id],
        |row| row.get(0),
    )?;
    let witness = generation.head.payload_path.with_file_name("seal.json");
    assert_eq!(fs::read(witness)?, inventory.as_bytes());
    // Even an equivalent JSON document cannot replace the catalog witness
    // captured at sealing. A retry can commit once the exact bytes match.
    replace_catalog_inventory(&db, &generation.head, &format!("{inventory} "))?;
    assert!(
        generation
            .commit::<()>(&records, |_| {
                panic!("a substituted catalog inventory reached publication")
            })
            .is_err()
    );
    assert_head(&db, &first, "old")?;
    replace_catalog_inventory(&db, &generation.head, &inventory)?;
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn publication_plans_include_unreachable_history_and_reject_growing_catalog_reads() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let before = db.publication_metadata_plan()?;
    let (_lease, generation, _records) = preparing(&db, "candidate")?;
    // This document is not reachable from the current DE/Corr heads. QC can
    // still inspect historical counts, so size it without decoding its JSON.
    db.write(|conn| {
        conn.execute("UPDATE artifact_generations SET state='COMMITTED',inventory_json=?1,artifacts_json='[]' WHERE generation_id=?2",
            params![" ".repeat(2 * 1024 * 1024), generation.head.generation_id])?;
        Ok(())
    })?;
    let after = db.publication_metadata_plan()?;
    assert!(after.memory_bytes > before.memory_bytes + 128 * 1024 * 1024);
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    let mut limits = after.limits;
    limits.max_json_bytes = 32;
    let bounded = db.with_inspection_limits(limits)?;
    let error = bounded.list_artifacts().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(after.with_additional_metadata(u64::MAX).is_err());
    Ok(())
}

#[cfg(unix)]
#[test]
fn a_symlinked_payload_root_is_rejected_before_and_after_sealing() -> Result<()> {
    for sealed in [false, true] {
        let (_root, db) = setup()?;
        let first = publish(&db, "old")?;
        let (mut lease, mut generation, records) = preparing(&db, "new")?;
        if sealed {
            generation.seal(&required(&records), &"a".repeat(64))?;
        }
        let payload = &generation.head.payload_path;
        let moved = payload.parent().unwrap().join("moved-payload");
        fs::rename(payload, &moved)?;
        std::os::unix::fs::symlink(&moved, payload)?;
        let result = if sealed {
            generation.commit(&records, |_| Ok(()))
        } else {
            generation.seal(&required(&records), &"a".repeat(64))
        };
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert_head(&db, &first, "old")?;
        assert_eq!(fs::read(moved.join("counts.tsv"))?, b"new");
        drop(generation);
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

#[test]
fn cancellation_during_input_or_payload_hashing_preserves_the_committed_head() -> Result<()> {
    for cancel_input in [true, false] {
        let (root, db) = setup()?;
        let first = publish(&db, "old")?;
        let value = "x".repeat(2 * 1024 * 1024);
        let source = root.path().join("external.tsv");
        let input = crate::test_support::write_witness("SOURCE", &source, &value)?;
        let (mut lease, mut generation, records) = preparing(&db, &value)?;
        let calls = AtomicUsize::new(0);
        let probe = || {
            if calls.fetch_add(1, Ordering::Relaxed) + 1 == 8 {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            Ok(())
        };
        let result = generation.prepare_seal(
            Some(&required(&records)),
            &"a".repeat(64),
            if cancel_input {
                std::slice::from_ref(&input)
            } else {
                &[]
            },
            &[],
            false,
            &Fence::unthrottled(&probe),
        );
        assert!(result.is_err());
        // Neither complete 2 MiB file needs to be hashed before cancellation is
        // noticed. Both paths use the real owned-job cancellation fence.
        assert_eq!(calls.load(Ordering::Relaxed), 8);
        assert_unsealed(&generation);
        assert_head(&db, &first, "old")?;
        assert!(generation.commit(&records, |_| Ok(())).is_err());
        lease.finish(JobOutcome::Interrupted, None)?;
        drop(generation);
        assert_eq!(db.recover_generations()?, 1);
        assert_eq!(db.list_job_attempts(1)?[0].state, "CANCELLED");
    }
    Ok(())
}

#[test]
fn caller_cancellation_during_commit_rehash_leaves_generation_sealed() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, &"x".repeat(2 * 1024 * 1024))?;
    generation.seal(&required(&records), &"a".repeat(64))?;

    let calls = AtomicUsize::new(0);
    let probe = || {
        if calls.fetch_add(1, Ordering::Relaxed) == 7 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = generation
        .commit_publication::<()>(
            &records,
            |_| panic!("interrupted publication reached completion"),
            JobOutcome::Succeeded,
            None,
            &Fence::unthrottled(&probe),
            CommitEvidence::default(),
        )
        .unwrap_err();

    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_head(&db, &first, "old")?;
    // A retry with a live caller can still commit the sealed generation.
    generation.commit(&records, |_| Ok(()))?;
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(generation.head().clone())
    );
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn publication_honors_scoped_tree_and_json_limits_without_replacing_the_head() -> Result<()> {
    for refused in ["entries", "depth", "json"] {
        let (_root, db) = setup()?;
        let first = publish(&db, "old")?;
        let mut limits = db.analysis_metadata_plan(false)?.limits;
        match refused {
            "entries" => limits.max_tree_entries = 2,
            "depth" => limits.max_tree_depth = 1,
            "json" => limits.max_json_bytes = 32,
            _ => unreachable!(),
        }
        let bounded = db.with_inspection_limits(limits)?;
        let (mut lease, mut generation, records) = preparing(&bounded, "new")?;
        if refused == "depth" {
            fs::create_dir_all(generation.head.payload_path.join("deep/nested"))?;
            fs::write(
                generation.head.payload_path.join("deep/nested/unexpected"),
                "x",
            )?;
        }
        let error = generation
            .seal(&required(&records), &"a".repeat(64))
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert_head(&db, &first, "old")?;
        assert_unsealed(&generation);
        drop(generation);
        lease.finish(JobOutcome::Failed, Some("publication limit test"))?;
    }
    Ok(())
}

#[test]
fn publication_rechecks_tree_limits_after_sealing() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan(false)?.limits;
    // Root, the empty de directory and the two outputs exactly fit.
    limits.max_tree_entries = 4;
    let bounded = db.with_inspection_limits(limits)?;
    let (mut lease, mut generation, records) = preparing(&bounded, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    fs::write(generation.head.payload_path.join("extra"), "unexpected")?;
    let error = generation.commit(&records, |_| Ok(())).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_head(&db, &first, "old")?;
    assert_eq!(db.list_job_attempts(1)?[0].state, "RUNNING");
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
