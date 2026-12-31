//! Generations that others are made from.
use super::*;

#[test]
fn quant_publication_rejects_wrong_subject_and_rolls_back_linked_artifacts() -> Result<()> {
    let (_root, db) = setup()?;
    let previous = publish_quant(&db, "old")?;
    let (mut lease, mut generation, records) = preparing_run(&db, "new", OutputGroup::Quant)?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let mut wrong_subject = records.clone();
    wrong_subject[0].run_accession = Some("RUN2".into());
    assert!(
        generation
            .commit(&wrong_subject, |db| complete_stage(db, OutputGroup::Quant))
            .is_err()
    );
    let mut linked = records.clone();
    linked[0].blob_id = Some("prepared-blob".into());
    linked[0].shared_path = Some("shared".into());
    let result: Result<()> = generation.commit(&linked, |db| {
        assert!(db.list_artifacts()?.iter().any(|record| {
            record.path == linked[0].path && record.blob_id == linked[0].blob_id
        }));
        complete_stage(db, OutputGroup::Quant)?;
        bail!("injected completion failure");
    });
    assert_eq!(
        result.unwrap_err().to_string(),
        "injected completion failure"
    );
    assert!(
        db.list_artifacts()?
            .iter()
            .all(|record| record.path != linked[0].path)
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")?,
        Some(previous.clone())
    );
    assert_eq!(
        db.generation_heads_for_subjects(OutputGroup::Quant, ["missing", "RUN1", "RUN1"])?,
        vec![previous.clone()]
    );
    assert!(
        db.generation_heads_for_subjects(OutputGroup::Extract, ["RUN1"])?
            .is_empty()
    );
    let pinned = ProjectPaths::new(db.path().parent().unwrap()).with_generation_heads(&db)?;
    assert!(
        pinned
            .quant_run_dir("RUN1")
            .starts_with(&previous.payload_path)
    );
    assert!(
        !pinned
            .quant_run_dir("RUN2")
            .starts_with(&previous.payload_path)
    );
    assert!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")?
            .is_none()
    );
    assert!(verify_selected(&db, OutputGroup::Quant, "RUN1")?);
    assert_eq!(
        db.run_state("RUN1")?.unwrap(),
        crate::RunState::QuantRunning
    );
    for record in db.list_artifacts_for_run(Some("RUN1"))? {
        assert_eq!(fs::read_to_string(record.path)?, "old");
    }
    lease.finish(JobOutcome::Failed, Some("test failure"))?;
    Ok(())
}

#[test]
fn raw_generation_pruning_requires_a_committed_consumer_and_keeps_its_manifest() -> Result<()> {
    let (_root, db) = setup()?;
    let (head, raw) = publish_download(&db, "reads")?;
    let (_, manifest) = consuming_quant(&db, &[])?;
    assert!(
        db.record_fastq_retention("RUN1", &manifest, &raw[0])
            .is_err()
    );
    let (_, manifest) = consuming_quant(&db, &raw)?;
    db.write(|conn| db.insert_retained_input(conn, "RUN1", &manifest, &raw[0]))?;
    fs::remove_file(&raw[0].path)?;
    assert!(!verify_selected(&db, OutputGroup::Download, "RUN1")?);
    fs::write(&raw[0].path, "reads")?;
    for artifact in &raw {
        db.record_fastq_retention("RUN1", &manifest, artifact)?;
        fs::remove_file(&artifact.path)?;
        db.delete_artifact(&artifact.path)?;
        assert!(verify_selected(&db, OutputGroup::Download, "RUN1")?);
    }
    let manifest_path = head.payload_path.join("manifests/download/RUN1.json");
    let forged = ManifestArtifact::snapshot("FASTQ_SINGLE", &manifest_path)?;
    assert!(
        db.record_fastq_retention("RUN1", &manifest, &forged)
            .is_err()
    );
    fs::remove_file(manifest_path)?;
    assert!(!verify_selected(&db, OutputGroup::Download, "RUN1")?);
    Ok(())
}

pub(super) fn consuming_quant(
    db: &Database,
    inputs: &[ManifestArtifact],
) -> Result<(GenerationHead, String)> {
    let (head, records) = publish_run(
        db,
        OutputGroup::Quant,
        &serde_json::to_string(inputs)?,
        inputs,
    )?;
    let manifest = records
        .into_iter()
        .find(|record| record.kind == ArtifactKind::Manifest)
        .unwrap();
    Ok((head, manifest.checksum))
}

#[test]
fn generation_pruning_requires_exact_committed_consumption_and_never_masks_corruption() -> Result<()>
{
    let (_root, db) = setup()?;
    let (producer, fastq) = publish_preprocess(&db, "reads")?;
    let (_, unrelated) = consuming_quant(&db, &[])?;
    let error = db
        .record_fastq_retention("RUN1", &unrelated, &fastq)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let (consumer, manifest) = consuming_quant(&db, std::slice::from_ref(&fastq))?;
    let error = db
        .record_fastq_retention("RUN1", &"b".repeat(64), &fastq)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    fs::remove_file(&fastq.path)?;
    let error = db
        .record_fastq_retention("RUN1", &manifest, &fastq)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(db.retained_inputs("RUN1")?.is_empty());
    db.write(|conn| db.insert_retained_input(conn, "RUN1", &manifest, &fastq))?;
    assert!(
        !verify_selected(&db, OutputGroup::Preprocess, "RUN1")?,
        "old retention records alone cannot authorize generation pruning"
    );
    fs::write(&fastq.path, "reads")?;
    assert!(db.record_fastq_retention("RUN1", &manifest, &fastq)?);
    assert!(verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
    fs::remove_file(&fastq.path)?;
    assert!(verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
    assert!(!db.record_fastq_retention("RUN1", &manifest, &fastq)?);
    fs::write(&fastq.path, "wrong")?;
    assert!(!verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
    let error = db
        .record_fastq_retention("RUN1", &manifest, &fastq)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    fs::remove_file(&fastq.path)?;
    let report = producer
        .payload_path
        .join("preprocess/RUN1/fasterp/fasterp.json");
    let forged = ManifestArtifact::snapshot("FASTQ_TRIMMED_SINGLE", &report)?;
    let error = db
        .record_fastq_retention("RUN1", &manifest, &forged)
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "report kind cannot be relabeled to permit pruning"
    );
    fs::remove_file(&report)?;
    assert!(!verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
    fs::write(&report, "reads")?;
    for (digest, valid) in [("b".repeat(64), false), (manifest, true)] {
        db.write(|connection| {
            connection.execute(
                "UPDATE generation_pruned_files SET quant_manifest_sha256 = ?1",
                [digest],
            )?;
            Ok(())
        })?;
        assert_eq!(
            verify_selected(&db, OutputGroup::Preprocess, "RUN1")?,
            valid
        );
    }
    let (next, _) = consuming_quant(&db, &[])?;
    assert_ne!(next.generation_id, consumer.generation_id);
    assert!(
        verify_selected(&db, OutputGroup::Preprocess, "RUN1")?,
        "replacement cannot erase historical pruning evidence"
    );
    replace_catalog_inventory(&db, &next, &" ".repeat(1024 * 1024))?;
    let mut limits = db.publication_metadata_plan()?.limits;
    limits.max_json_bytes = 64 * 1024;
    assert_eq!(
        db.with_inspection_limits(limits)?
            .verified_retained_inputs("RUN1")?,
        [fastq],
    );
    Ok(())
}

#[test]
fn rejected_qc_publication_and_failed_registration_are_atomic() -> Result<()> {
    let (_root, db) = setup()?;
    let (previous, _) = publish_preprocess(&db, "old")?;
    let (mut lease, mut generation, records) = preparing_run(&db, "new", OutputGroup::Preprocess)?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let reject = |generation: &mut Generation, rollback: bool| {
        generation.commit_publication(
            &records,
            |db| {
                db.set_run_state("RUN1", RunState::PreprocessFailed, Some("QC rejected"))?;
                let message = if rollback {
                    "must roll back"
                } else {
                    "QC rejected"
                };
                db.append_event("preprocess", Some("RUN1"), message, serde_json::json!({}))?;
                anyhow::ensure!(!rollback, "injected publication failure");
                Ok(())
            },
            JobOutcome::Failed,
            Some("QC rejected"),
            &Fence::never(),
            CommitEvidence::default(),
        )
    };
    assert_eq!(
        reject(&mut generation, true).unwrap_err().to_string(),
        "injected publication failure"
    );
    assert_selected(&db, OutputGroup::Preprocess, "RUN1", &previous)?;
    assert_eq!(
        db.run_state("RUN1")?.unwrap(),
        crate::RunState::PreprocessRunning
    );
    assert_eq!(db.list_job_attempts(1)?[0].state, "RUNNING");
    reject(&mut generation, false)?;
    lease.finish(JobOutcome::Failed, None)?;
    assert_selected(&db, OutputGroup::Preprocess, "RUN1", generation.head())?;
    assert_eq!(
        db.run_state("RUN1")?.unwrap(),
        crate::RunState::PreprocessFailed
    );
    let attempts = db.list_job_attempts(1)?;
    assert_eq!(attempts[0].state, "FAILED");
    assert_eq!(attempts[0].last_error.as_deref(), Some("QC rejected"));
    assert!(verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
    assert!(
        !db.list_events(100)?
            .iter()
            .any(|event| event.message == "must roll back")
    );
    Ok(())
}
