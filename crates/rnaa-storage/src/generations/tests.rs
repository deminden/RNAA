use super::*;
use crate::error::{Condition, condition};
use crate::test_support::project_stage;
use crate::test_support::{reference_bundle, retry_while_busy, run_record, write_artifact};
use crate::{
    ArtifactKind, ProjectStageState, RunState,
    jobs::{JobLease, JobStage},
    util::{Sha256, file_checksum},
};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};
mod bindings;
mod inspection;
mod lineage;
mod publication;
mod reuse;

pub(super) type PreparedGeneration = (JobLease, Generation, Vec<ArtifactRecord>);

#[track_caller]
pub(super) fn assert_selected(
    db: &Database,
    group: OutputGroup,
    subject: &str,
    expected: &GenerationHead,
) -> Result<()> {
    let selected = db.generation_head(group, subject)?;
    assert_eq!(selected.as_ref(), Some(expected));
    Ok(())
}

fn verify_selected(db: &Database, group: OutputGroup, subject: &str) -> Result<bool> {
    let head = db
        .generation_head(group, subject)?
        .context("missing selected generation")?;
    db.verify_selected_generation_head(&head, &Fence::never())
}

fn reusable(db: &Database, head: &GenerationHead) -> Result<VerifiedGenerationReuse> {
    db.prepare_generation_reuse(head, &Fence::never())?
        .context("expected a verified retained generation")
}

pub(crate) fn make_payload_writable(path: impl AsRef<Path>) -> Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let path = path.as_ref();
        let mut permissions = fs::metadata(path)?.permissions();
        permissions.set_mode(permissions.mode() | 0o200);
        fs::set_permissions(path, permissions)?;
    }
    #[cfg(not(unix))]
    {
        let path = path.as_ref();
        let mut permissions = fs::metadata(path)?.permissions();
        permissions.set_readonly(false);
        fs::set_permissions(path, permissions)?;
    }
    Ok(())
}

pub(super) use crate::test_support::temp_project as setup;

pub(super) fn maintenance_fixture(db: &Database) -> Result<(fs::File, Database)> {
    // Another test can briefly inherit a lock between fork and exec.
    retry_while_busy(|| pins::maintenance_database(db), Option::is_none)?
        .context("test maintenance lock remained busy")
}

pub(super) fn fixture_lease(
    db: &Database,
    stage: JobStage,
    run: Option<&str>,
    ready: &[RunState],
    request: &str,
) -> Result<JobLease> {
    let lease = retry_while_busy(
        || JobLease::try_acquire(db, stage, run, ready),
        Option::is_none,
    )?
    .with_context(|| format!("could not acquire {} fixture writer lease", stage.as_str()))?;
    lease.database().set_job_request(request)?;
    Ok(lease)
}

pub(super) fn preparing_counts(
    db: &Database,
    value: &str,
    names: &[&str],
    mark_running: bool,
) -> Result<PreparedGeneration> {
    let lease = fixture_lease(db, JobStage::Deseq2, None, &[], &"a".repeat(64))?;
    let owned = lease.database();
    if mark_running {
        owned.set_project_stage_state("deseq2", ProjectStageState::Running, None)?;
    }
    let generation = Generation::begin(&owned, OutputGroup::De)?;
    let files = names.iter().map(|name| {
        (
            ArtifactKind::Counts,
            generation.head.payload_path.join(name),
        )
    });
    let records = write_outputs(db, None, value, files)?;
    Ok((lease, generation, records))
}

fn preparing(db: &Database, value: &str) -> Result<PreparedGeneration> {
    preparing_counts(db, value, &["counts.tsv", "normalized.tsv"], true)
}
fn ensure_run(db: &Database) -> Result<()> {
    use crate::RunState;
    if db.get_run_for_ingest("RUN1")?.is_none() {
        db.upsert_run(&run_record(db, "RUN1", RunState::Verified))?;
    }
    Ok(())
}

pub(super) fn begin_run_generation(
    db: &Database,
    group: OutputGroup,
    ready: &[crate::RunState],
    request: &str,
) -> Result<(JobLease, Generation)> {
    let lease = fixture_lease(db, group.as_str().parse()?, Some("RUN1"), ready, request)?;
    let generation = Generation::begin(&lease.database(), group)?;
    Ok((lease, generation))
}

fn write_outputs(
    db: &Database,
    run: Option<&str>,
    value: &str,
    files: impl IntoIterator<Item = (ArtifactKind, PathBuf)>,
) -> Result<Vec<ArtifactRecord>> {
    files
        .into_iter()
        .map(|(kind, path)| write_artifact(db, kind, &path, run, value))
        .collect()
}

fn preparing_run(db: &Database, value: &str, group: OutputGroup) -> Result<PreparedGeneration> {
    let ready: &[RunState] = match group {
        OutputGroup::Download => &[
            RunState::Resolved,
            RunState::Verified,
            RunState::DownloadFailed,
        ],
        OutputGroup::Preprocess => &[
            RunState::Verified,
            RunState::PreprocessDone,
            RunState::PreprocessFailed,
            RunState::QuantDone,
        ],
        OutputGroup::Quant => &[
            RunState::Verified,
            RunState::PreprocessDone,
            RunState::QuantDone,
        ],
        _ => bail!("unsupported run publication fixture"),
    };
    ensure_run(db)?;
    let (lease, generation) = begin_run_generation(db, group, ready, &"a".repeat(64))?;
    let paths = generation.paths(&ProjectPaths::new(db.path().parent().unwrap()))?;
    let files = match group {
        OutputGroup::Download => [
            (
                ArtifactKind::FastqSingle,
                paths.raw_run_dir("RUN1").join("lane1.fastq"),
            ),
            (
                ArtifactKind::FastqSingle,
                paths.raw_run_dir("RUN1").join("lane2.fastq"),
            ),
            (
                ArtifactKind::Manifest,
                paths.manifest_path("download", "RUN1"),
            ),
        ],
        OutputGroup::Preprocess => [
            (ArtifactKind::FastqTrimmedSingle, "trimmed.fastq"),
            (ArtifactKind::PreprocessReport, "fasterp.json"),
            (ArtifactKind::Manifest, "rnaa_preprocess_manifest.json"),
        ]
        .map(|(kind, name)| (kind, generation.head().preprocess_dir().join(name))),
        OutputGroup::Quant => [
            (ArtifactKind::QuantAbundanceH5, "abundance.h5"),
            (ArtifactKind::QuantRunInfo, "run_info.json"),
            (ArtifactKind::Manifest, "rnaa_quant_manifest.json"),
        ]
        .map(|(kind, name)| (kind, paths.quant_run_dir("RUN1").join(name))),
        _ => unreachable!(),
    };
    Ok((
        lease,
        generation,
        write_outputs(db, Some("RUN1"), value, files)?,
    ))
}

fn complete_stage(db: &Database, group: OutputGroup) -> Result<()> {
    let state = match group {
        OutputGroup::De => {
            db.set_project_stage_state("deseq2", ProjectStageState::Done, None)?;
            return record_completion(db, "deseq2", None);
        }
        OutputGroup::Refs => return record_completion(db, "refs", None),
        OutputGroup::Download => RunState::Verified,
        OutputGroup::Preprocess => RunState::PreprocessDone,
        OutputGroup::Quant => RunState::QuantDone,
        _ => bail!("unsupported run publication fixture"),
    };
    db.set_run_state("RUN1", state, None)?;
    record_completion(db, group.as_str(), Some("RUN1"))
}

fn record_completion(db: &Database, stage: &str, run: Option<&str>) -> Result<()> {
    db.append_event(
        stage,
        run,
        &format!("{stage} generation completed"),
        serde_json::json!({}),
    )
}

fn publish_run(
    db: &Database,
    group: OutputGroup,
    value: &str,
    inputs: &[ManifestArtifact],
) -> Result<(GenerationHead, Vec<ArtifactRecord>)> {
    commit_fixture(
        preparing_run(db, value, group)?,
        inputs,
        &"a".repeat(64),
        |db| complete_stage(db, group),
    )
}

fn publish_quant(db: &Database, value: &str) -> Result<GenerationHead> {
    Ok(publish_run(db, OutputGroup::Quant, value, &[])?.0)
}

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

fn publish_download(db: &Database, value: &str) -> Result<(GenerationHead, Vec<ManifestArtifact>)> {
    let (head, records) = publish_run(db, OutputGroup::Download, value, &[])?;
    let inputs = records[..2].iter().map(ManifestArtifact::from).collect();
    Ok((head, inputs))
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

fn publish_preprocess(db: &Database, value: &str) -> Result<(GenerationHead, ManifestArtifact)> {
    let (head, records) = publish_run(db, OutputGroup::Preprocess, value, &[])?;
    Ok((head, ManifestArtifact::from(&records[0])))
}

fn consuming_quant(db: &Database, inputs: &[ManifestArtifact]) -> Result<(GenerationHead, String)> {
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

#[test]
fn changed_inputs_and_invalid_inventories_cannot_be_published_or_reused() -> Result<()> {
    let (root, db) = setup()?;
    let previous = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    let input = root.path().join("source.fastq");
    fs::write(&input, "input")?;
    let snapshot = ManifestArtifact::snapshot("FASTQ_SINGLE", &input)?;
    fs::write(&input, "other")?;
    assert!(
        generation
            .seal_with_inputs(&required(&records), &"a".repeat(64), &[snapshot])
            .is_err()
    );
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(previous.clone())
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, Some("input changed"))?;
    let validated = db
        .current_seal(OutputGroup::De, db.project_id(), true)?
        .unwrap();
    for duplicate in [false, true] {
        let mut seal = validated.clone();
        if duplicate {
            seal.files.insert(0, seal.files[0].clone());
        } else {
            seal.files.reverse();
        }
        replace_fixture_seal(&db, &seal)?;
        assert!(
            db.generation_head(OutputGroup::De, db.project_id())
                .is_err()
        );
        assert!(
            ProjectPaths::new(root.path())
                .with_generation_heads(&db)
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn a_selected_head_with_a_mismatched_catalog_subject_is_rejected() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "result")?;
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET subject='other' WHERE generation_id=?1",
            [&head.generation_id],
        )?;
        Ok(())
    })?;
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())
            .is_err()
    );
    assert!(db.generation_heads().is_err());
    Ok(())
}

fn required(records: &[ArtifactRecord]) -> Vec<PathBuf> {
    records.iter().map(|r| PathBuf::from(&r.path)).collect()
}

pub(super) fn replace_catalog_inventory(
    db: &Database,
    head: &GenerationHead,
    json: &str,
) -> Result<()> {
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET inventory_json=?1 WHERE generation_id=?2",
            params![json, head.generation_id],
        )?;
        Ok(())
    })
}

fn replace_fixture_seal(db: &Database, seal: &Seal) -> Result<()> {
    let json = serde_json::to_string(seal)?;
    fs::write(
        seal.head.payload_path.parent().unwrap().join("seal.json"),
        &json,
    )?;
    replace_catalog_inventory(db, &seal.head, &json)
}

fn set_fixture_state(db: &Database, head: &GenerationHead, state: &str) -> Result<()> {
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET state=?1 WHERE generation_id=?2",
            params![state, head.generation_id],
        )?;
        Ok(())
    })
}
fn publish(db: &Database, value: &str) -> Result<GenerationHead> {
    publish_de_fixture(db, value, &[], |db| complete_stage(db, OutputGroup::De))
}

fn publish_de_fixture(
    db: &Database,
    value: &str,
    inputs: &[ManifestArtifact],
    complete: impl FnOnce(&Database) -> Result<()>,
) -> Result<GenerationHead> {
    Ok(commit_fixture(preparing(db, value)?, inputs, &"a".repeat(64), complete)?.0)
}

pub(super) fn counts_input(head: &GenerationHead) -> Result<ManifestArtifact> {
    ManifestArtifact::snapshot("COUNTS", &head.payload_path.join("counts.tsv"))
}

pub(crate) fn publish_counts_fixture(
    db: &Database,
    value: &str,
    inputs: &[ManifestArtifact],
) -> Result<GenerationHead> {
    let fixture = preparing_counts(db, value, &["counts.tsv"], false)?;
    Ok(commit_fixture(fixture, inputs, &"a".repeat(64), |_| Ok(()))?.0)
}

pub(super) fn commit_fixture(
    (mut lease, mut generation, records): PreparedGeneration,
    inputs: &[ManifestArtifact],
    request: &str,
    complete: impl FnOnce(&Database) -> Result<()>,
) -> Result<(GenerationHead, Vec<ArtifactRecord>)> {
    generation.seal_with_inputs(&required(&records), request, inputs)?;
    generation.commit(&records, complete)?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok((generation.head.clone(), records))
}
fn assert_head(db: &Database, expected: &GenerationHead, value: &str) -> Result<()> {
    assert_selected(db, OutputGroup::De, db.project_id(), expected)?;
    assert_generation_records(db, expected, 2, value)
}

fn assert_generation_records(
    db: &Database,
    expected: &GenerationHead,
    count: usize,
    value: &str,
) -> Result<()> {
    let records = db.list_artifacts_for_run(expected.run_accession())?;
    assert_eq!(records.len(), count);
    for record in records {
        assert!(Path::new(&record.path).starts_with(&expected.payload_path));
        assert_eq!(fs::read_to_string(&record.path)?, value);
        assert_eq!(
            file_checksum::<Sha256>(Path::new(&record.path))?,
            record.checksum
        );
    }
    Ok(())
}

#[test]
fn replacing_a_generation_preserves_old_readers_and_retires_old_registry_entries() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let pinned = ProjectPaths::new(db.path().parent().unwrap()).with_generation_heads(&db)?;
    let next = publish(&db, "new")?;
    assert_ne!(first.generation_id, next.generation_id);
    assert_head(&db, &next, "new")?;
    assert_eq!(
        fs::read_to_string(first.payload_path.join("counts.tsv"))?,
        "old"
    );
    assert_eq!(pinned.de_dir, first.payload_path.join("de"));
    assert_eq!(db.list_job_attempts(2)?[0].state, "SUCCEEDED");
    assert_eq!(project_stage(&db, "deseq2")?.state, ProjectStageState::Done);
    Ok(())
}

#[test]
fn publication_failure_rolls_back_head_artifacts_state_event_and_attempt() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let result: Result<()> = generation.commit(&records, |db| {
        db.set_project_stage_state("deseq2", ProjectStageState::Done, None)?;
        db.append_event("deseq2", None, "must roll back", serde_json::json!({}))?;
        bail!("injected registration failure");
    });
    assert!(result.is_err());
    assert_head(&db, &first, "old")?;
    assert_eq!(
        project_stage(&db, "deseq2")?.state,
        ProjectStageState::Running
    );
    assert_eq!(db.list_job_attempts(1)?[0].state, "RUNNING");
    assert!(
        !db.list_events(100)?
            .iter()
            .any(|event| event.message == "must roll back")
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, Some("publication failed"))?;
    Ok(())
}

#[test]
fn missing_seals_and_incomplete_catalog_heads_never_count_as_valid_generations() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "valid")?;
    assert!(verify_selected(&db, OutputGroup::De, db.project_id())?);
    fs::write(
        head.payload_path.parent().unwrap().join("seal.json"),
        "damaged seal",
    )?;
    assert!(!verify_selected(&db, OutputGroup::De, db.project_id())?);
    set_fixture_state(&db, &head, "SEALED")?;
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())
            .is_err()
    );
    assert!(
        ProjectPaths::new(db.path().parent().unwrap())
            .with_generation_heads(&db)
            .is_err()
    );
    Ok(())
}

#[test]
fn missing_outputs_mutated_seals_and_cancelled_workers_cannot_publish() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    let mut required = required(&records);
    let file = &required[0];
    let alias = file
        .parent()
        .unwrap()
        .join(".")
        .join(file.file_name().unwrap());
    assert_ne!(alias.as_os_str(), file.as_os_str());
    required[0] = alias;
    let payload = &generation.head.payload_path;
    let empty = payload.join("empty.tsv");
    fs::write(&empty, b"")?;
    for invalid in [empty, payload.join("missing.tsv")] {
        required.push(invalid);
        assert!(generation.seal(&required, &"a".repeat(64)).is_err());
        required.pop();
    }
    generation.seal(&required, &"a".repeat(64))?;
    let path = &records[0].path;
    let sealed = fs::metadata(path)?.permissions();
    #[cfg(unix)]
    assert!(sealed.readonly());
    make_payload_writable(path)?;
    fs::write(path, "bad")?;
    fs::set_permissions(path, sealed.clone())?;
    assert!(generation.commit(&records, |_| Ok(())).is_err());
    assert_head(&db, &first, "old")?;
    make_payload_writable(path)?;
    fs::write(path, "new")?;
    fs::set_permissions(path, sealed)?;
    assert!(db.cancel_job(lease.attempt_id())?);
    assert!(generation.commit(&records, |_| Ok(())).is_err());
    assert_head(&db, &first, "old")?;
    lease.finish(JobOutcome::Failed, None)?;
    drop(generation);
    assert_eq!(db.recover_generations()?, 1);
    assert_eq!(db.list_job_attempts(1)?[0].state, "CANCELLED");
    Ok(())
}

#[test]
fn atomic_contexts_close_and_panics_do_not_leak_partial_writes() -> Result<()> {
    let (_root, db) = setup()?;
    let escaped = db.atomic(|context| {
        context.set_project_stage_state("corr", ProjectStageState::Pending, None)?;
        assert_eq!(
            project_stage(context, "corr")?.state,
            ProjectStageState::Pending
        );
        Ok(context.clone())
    })?;
    assert!(
        escaped
            .set_project_stage_state("corr", ProjectStageState::Done, None)
            .is_err()
    );
    let panic = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _: Result<()> = db.atomic(|context| {
            context.set_project_stage_state("corr", ProjectStageState::Done, None)?;
            panic!("injected atomic callback panic");
        });
    }));
    assert!(panic.is_err());
    assert_eq!(
        project_stage(&db, "corr")?.state,
        ProjectStageState::Pending
    );
    db.set_project_stage_state("corr", ProjectStageState::Failed, None)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn seals_reject_output_links_outside_the_generation() -> Result<()> {
    let (root, db) = setup()?;
    let (_lease, mut generation, records) = preparing(&db, "new")?;
    let outside = root.path().join("outside");
    fs::write(&outside, "unsafe")?;
    std::os::unix::fs::symlink(&outside, generation.head.payload_path.join("link"))?;
    assert!(
        generation
            .seal(&required(&records), &"a".repeat(64))
            .is_err()
    );
    Ok(())
}

fn kill_stage_worker(db: &Database, root: &Path, operation: &str, phase: &str) -> Result<()> {
    let (mut child, reached) = spawn_logged(root, "generations::tests::crash_worker", |command| {
        command
            .env("RNAA_TEST_GENERATION_OPERATION", operation)
            .env("RNAA_TEST_STAGE_GENERATION_ROOT", root)
            .env("RNAA_TEST_GENERATION_PHASE", phase);
    })?;
    assert_eq!(reached, phase);
    child.terminate()?;
    let attempt = db
        .list_job_attempts(1)?
        .pop()
        .context("missing crash attempt")?;
    recover_crashed_generation(db, &attempt)
}

pub(super) fn recover_crashed_generation(
    db: &Database,
    attempt: &crate::jobs::JobAttempt,
) -> Result<()> {
    assert_eq!(
        db.recover_jobs_with(|| Ok(attempt.lease_expires_ms - 1))?,
        0
    );
    assert_eq!(
        db.recover_jobs_with(|| Ok(attempt.lease_expires_ms))?,
        usize::from(attempt.state == "RUNNING")
    );
    db.recover_generations()?;
    Ok(())
}

const CRASH_PHASES: [&str; 4] = ["files", "sealed", "transaction", "committed"];

fn assert_recovered_stage(
    db: &Database,
    previous: &GenerationHead,
    committed: bool,
    artifacts: usize,
) -> Result<()> {
    let group = previous.output_group;
    let current = db
        .generation_head(group, &previous.subject)?
        .context("missing recovered head")?;
    assert_eq!(current == *previous, !committed);
    assert_eq!(current.generation_id == previous.generation_id, !committed);
    assert!(db.verify_generation_head(&current)?);
    assert_generation_records(
        db,
        &current,
        artifacts,
        if committed { "new" } else { "old" },
    )?;
    assert_eq!(
        db.list_job_attempts(1)?[0].state,
        if committed {
            "SUCCEEDED"
        } else {
            "INTERRUPTED"
        }
    );
    let completion = format!("{} generation completed", previous.stage);
    let completed = db
        .list_events(100)?
        .iter()
        .filter(|event| event.message == completion)
        .count();
    assert_eq!(completed, if committed { 2 } else { 1 });
    Ok(())
}

fn crash_fixture(db: &Database, group: OutputGroup, value: &str) -> Result<PreparedGeneration> {
    match group {
        OutputGroup::De => preparing(db, value),
        OutputGroup::Refs => preparing_reference(db, value),
        group => preparing_run(db, value, group),
    }
}

fn check_publication_crashes(
    group: OutputGroup,
    artifacts: usize,
    verify: impl Fn(&Database, &GenerationHead, &ProjectPaths, bool) -> Result<()>,
) -> Result<()> {
    for phase in CRASH_PHASES {
        let (root, db) = setup()?;
        let (previous, _) = commit_fixture(
            crash_fixture(&db, group, "old")?,
            &[],
            &"a".repeat(64),
            |db| complete_stage(db, group),
        )?;
        let base = ProjectPaths::new(root.path());
        let pinned = match group {
            OutputGroup::De => base,
            OutputGroup::Refs | OutputGroup::Preprocess => previous.paths(&base)?,
            _ => base.with_generation_heads(&db)?,
        };
        kill_stage_worker(&db, root.path(), group.as_str(), phase)?;
        let committed = phase == "committed";
        assert_recovered_stage(&db, &previous, committed, artifacts)?;
        verify(&db, &previous, &pinned, committed)?;
    }
    Ok(())
}

fn check_run_crashes(group: OutputGroup, [succeeded, failed]: [RunState; 2]) -> Result<()> {
    check_publication_crashes(group, 3, |db, previous, pinned, committed| {
        assert_eq!(
            db.run_state(&previous.subject)?.unwrap(),
            if committed { succeeded } else { failed }
        );
        let previous_path = match group {
            OutputGroup::Download => pinned.raw_run_dir("RUN1").join("lane1.fastq"),
            OutputGroup::Preprocess => previous.preprocess_dir().join("trimmed.fastq"),
            OutputGroup::Quant => {
                let current = ProjectPaths::new(&pinned.root).with_generation_heads(db)?;
                assert_eq!(
                    fs::read_to_string(current.quant_run_dir("RUN1").join("abundance.h5"))?,
                    if committed { "new" } else { "old" }
                );
                pinned.quant_run_dir("RUN1").join("abundance.h5")
            }
            _ => unreachable!(),
        };
        assert_eq!(fs::read_to_string(previous_path)?, "old");
        Ok(())
    })
}

#[test]
fn crash_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_TEST_STAGE_GENERATION_ROOT") else {
        return Ok(());
    };
    let phase = std::env::var("RNAA_TEST_GENERATION_PHASE")?;
    let db = Database::open(Path::new(&root))?;
    let operation = std::env::var("RNAA_TEST_GENERATION_OPERATION")?;
    if operation == "retention" {
        return crash_retention(&db, &phase);
    }
    let group: OutputGroup = operation.parse()?;
    let (_lease, mut generation, records) = crash_fixture(&db, group, "new")?;
    if phase == "files" {
        return park_ready(&phase);
    }
    generation.seal(&required(&records), &"a".repeat(64))?;
    if phase == "sealed" {
        return park_ready(&phase);
    }
    generation.commit(&records, |db| {
        complete_stage(db, group)?;
        if phase == "transaction" {
            return park_ready(&phase);
        }
        Ok(())
    })?;
    park_ready(&phase)
}

#[test]
fn killed_downloads_never_expose_mixed_lane_sets_or_partial_completion() -> Result<()> {
    check_run_crashes(
        OutputGroup::Download,
        [RunState::Verified, RunState::DownloadFailed],
    )
}

#[test]
fn killed_preprocessing_preserves_complete_generations_and_pinned_readers() -> Result<()> {
    check_run_crashes(
        OutputGroup::Preprocess,
        [RunState::PreprocessDone, RunState::PreprocessFailed],
    )
}

fn crash_retention(db: &Database, phase: &str) -> Result<()> {
    let _lease = JobLease::try_acquire(
        db,
        crate::jobs::JobStage::Retention,
        Some("RUN1"),
        &[crate::RunState::QuantDone],
    )?
    .unwrap();
    let owned = _lease.database();
    let record = db
        .list_artifacts_for_run(Some("RUN1"))?
        .into_iter()
        .find(|record| record.kind == ArtifactKind::FastqTrimmedSingle)
        .unwrap();
    let fastq = ManifestArtifact::snapshot(record.kind.as_str(), Path::new(&record.path))?;
    let consumer = db.current_seal(OutputGroup::Quant, "RUN1", true)?.unwrap();
    owned.record_fastq_retention("RUN1", quant_manifest_digest(&consumer).unwrap(), &fastq)?;
    if phase == "intent" {
        return park_ready(phase);
    }
    fs::remove_file(&fastq.path)?;
    if phase == "unlinked" {
        return park_ready(phase);
    }
    owned.delete_artifact(&fastq.path)?;
    park_ready(phase)
}

#[test]
fn killed_retention_retries_each_durable_removal_boundary_without_demoting_counts() -> Result<()> {
    for phase in ["intent", "unlinked", "registry"] {
        let (root, db) = setup()?;
        let (_, fastq) = publish_preprocess(&db, "reads")?;
        let (_, manifest) = consuming_quant(&db, std::slice::from_ref(&fastq))?;
        kill_stage_worker(&db, root.path(), "retention", phase)?;
        assert_eq!(db.run_state("RUN1")?.unwrap(), crate::RunState::QuantDone);
        assert_eq!(db.list_job_attempts(1)?[0].state, "INTERRUPTED");
        assert!(verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
        assert!(verify_selected(&db, OutputGroup::Quant, "RUN1")?);
        let mut lease = JobLease::try_acquire(
            &db,
            crate::jobs::JobStage::Retention,
            Some("RUN1"),
            &[crate::RunState::QuantDone],
        )?
        .unwrap();
        let owned = lease.database();
        owned.record_fastq_retention("RUN1", &manifest, &fastq)?;
        if Path::new(&fastq.path).exists() {
            fs::remove_file(&fastq.path)?;
        }
        owned.delete_artifact(&fastq.path)?;
        lease.finish(JobOutcome::Succeeded, None)?;
        assert!(verify_selected(&db, OutputGroup::Preprocess, "RUN1")?);
        assert!(verify_selected(&db, OutputGroup::Quant, "RUN1")?);
        assert_eq!(db.retained_inputs("RUN1")?.len(), 1);
        assert_eq!(db.run_state("RUN1")?.unwrap(), crate::RunState::QuantDone);
    }
    Ok(())
}

#[test]
fn pruning_authorization_rolls_back_all_evidence_when_registration_fails() -> Result<()> {
    let (_root, db) = setup()?;
    let (_, fastqs) = publish_download(&db, "reads")?;
    let (_, manifest) = consuming_quant(&db, &fastqs)?;
    db.write(|connection| {
        connection.execute_batch(
            "CREATE TRIGGER fail_pruning BEFORE INSERT ON generation_pruned_files
                WHEN (SELECT COUNT(*) FROM generation_pruned_files) = 1
                BEGIN SELECT RAISE(ABORT, 'injected'); END;",
        )?;
        Ok(())
    })?;
    let error = db
        .authorize_fastq_retention("RUN1", &fastqs, |selected| {
            assert_eq!(selected, manifest);
            Ok(())
        })
        .unwrap_err();
    assert!(error.to_string().contains("injected"));
    assert!(db.retained_inputs("RUN1")?.is_empty());
    assert!(fastqs.iter().all(|fastq| Path::new(&fastq.path).is_file()));
    assert!(verify_selected(&db, OutputGroup::Download, "RUN1")?);
    Ok(())
}

#[test]
fn killed_quant_producers_preserve_complete_outputs_and_atomic_run_completion() -> Result<()> {
    check_run_crashes(
        OutputGroup::Quant,
        [RunState::QuantDone, RunState::QuantFailed],
    )
}

#[test]
fn killed_processes_expose_one_complete_generation_at_every_publication_boundary() -> Result<()> {
    check_publication_crashes(OutputGroup::De, 2, |db, previous, _, committed| {
        if committed {
            assert_eq!(project_stage(db, "deseq2")?.state, ProjectStageState::Done);
        } else {
            let hidden: i64 = db.read(|connection| Ok(connection.query_row("SELECT COUNT(*) FROM artifact_generations WHERE state IN ('BUILDING','SEALED')", [], |row| row.get(0))?))?;
            assert_eq!(hidden, 0);
        }
        assert_eq!(
            fs::read_to_string(previous.payload_path.join("counts.tsv"))?,
            "old"
        );
        Ok(())
    })
}
fn preparing_reference(db: &Database, value: &str) -> Result<PreparedGeneration> {
    let lease = JobLease::try_acquire_reference(db, "reference_test")?.unwrap();
    let owned = lease.database();
    owned.set_job_request(&"a".repeat(64))?;
    let generation = Generation::begin(&owned, OutputGroup::Refs)?;
    let bundle = reference_bundle(db, &generation)?;
    let outputs = bundle
        .payloads()
        .unwrap()
        .into_iter()
        .chain([(ArtifactKind::Manifest, bundle.manifest_path.as_path())])
        .map(|(kind, path)| (kind, path.to_owned()));
    let records = write_outputs(db, None, value, outputs)?;
    Ok((lease, generation, records))
}
#[test]
fn killed_reference_producers_keep_one_complete_bundle_and_pinned_readers() -> Result<()> {
    check_publication_crashes(OutputGroup::Refs, 6, |db, old, pinned, _| {
        assert!(db.verify_generation_head(old)?);
        assert_eq!(
            fs::read_to_string(
                pinned
                    .reference_dir("reference_test")
                    .join("kallisto.index")
            )?,
            "old"
        );
        Ok(())
    })
}
#[test]
fn failed_reference_registration_rolls_back_the_entire_replacement() -> Result<()> {
    let (_root, db) = setup()?;
    let (old, _) = commit_fixture(
        preparing_reference(&db, "old")?,
        &[],
        &"a".repeat(64),
        |db| complete_stage(db, OutputGroup::Refs),
    )?;
    let (mut lease, mut generation, records) = preparing_reference(&db, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    assert!(
        generation
            .commit(&records, |db| -> Result<()> {
                complete_stage(db, OutputGroup::Refs)?;
                bail!("injected reference failure")
            })
            .is_err()
    );
    lease.finish(JobOutcome::Failed, Some("injected failure"))?;
    assert_selected(&db, OutputGroup::Refs, "reference_test", &old)?;
    assert!(db.verify_generation_head(&old)?);
    assert_eq!(db.list_artifacts()?.len(), 6);
    assert_eq!(
        db.list_events(100)?
            .iter()
            .filter(|event| event.message == "refs generation completed")
            .count(),
        1
    );
    Ok(())
}
