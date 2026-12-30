//! Workers that are killed at every step of a publication.
use super::*;

pub(super) fn kill_stage_worker(
    db: &Database,
    root: &Path,
    operation: &str,
    phase: &str,
) -> Result<()> {
    let (mut child, reached) = spawn_logged(
        root,
        "generations::tests::crashes::crash_worker",
        |command| {
            command
                .env("RNAA_TEST_GENERATION_OPERATION", operation)
                .env("RNAA_TEST_STAGE_GENERATION_ROOT", root)
                .env("RNAA_TEST_GENERATION_PHASE", phase);
        },
    )?;
    assert_eq!(reached, phase);
    child.terminate()?;
    let attempt = db
        .list_job_attempts(1)?
        .pop()
        .context("missing crash attempt")?;
    recover_crashed_generation(db, &attempt)
}

pub(in crate::generations) fn recover_crashed_generation(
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

pub(super) const CRASH_PHASES: [&str; 4] = ["files", "sealed", "transaction", "committed"];

pub(super) fn assert_recovered_stage(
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

pub(super) fn crash_fixture(
    db: &Database,
    group: OutputGroup,
    value: &str,
) -> Result<PreparedGeneration> {
    match group {
        OutputGroup::De => preparing(db, value),
        OutputGroup::Refs => preparing_reference(db, value),
        group => preparing_run(db, value, group),
    }
}

pub(super) fn check_publication_crashes(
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

pub(super) fn check_run_crashes(
    group: OutputGroup,
    [succeeded, failed]: [RunState; 2],
) -> Result<()> {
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
pub(super) fn crash_worker() -> Result<()> {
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
pub(super) fn killed_downloads_never_expose_mixed_lane_sets_or_partial_completion() -> Result<()> {
    check_run_crashes(
        OutputGroup::Download,
        [RunState::Verified, RunState::DownloadFailed],
    )
}

#[test]
pub(super) fn killed_preprocessing_preserves_complete_generations_and_pinned_readers() -> Result<()>
{
    check_run_crashes(
        OutputGroup::Preprocess,
        [RunState::PreprocessDone, RunState::PreprocessFailed],
    )
}

pub(super) fn crash_retention(db: &Database, phase: &str) -> Result<()> {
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
pub(super) fn killed_retention_retries_each_durable_removal_boundary_without_demoting_counts()
-> Result<()> {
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
pub(super) fn pruning_authorization_rolls_back_all_evidence_when_registration_fails() -> Result<()>
{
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
pub(super) fn killed_quant_producers_preserve_complete_outputs_and_atomic_run_completion()
-> Result<()> {
    check_run_crashes(
        OutputGroup::Quant,
        [RunState::QuantDone, RunState::QuantFailed],
    )
}

#[test]
pub(super) fn killed_processes_expose_one_complete_generation_at_every_publication_boundary()
-> Result<()> {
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
pub(super) fn preparing_reference(db: &Database, value: &str) -> Result<PreparedGeneration> {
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
pub(super) fn killed_reference_producers_keep_one_complete_bundle_and_pinned_readers() -> Result<()>
{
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
pub(super) fn failed_reference_registration_rolls_back_the_entire_replacement() -> Result<()> {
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
