mod consumers;
use consumers::consuming_quant;
mod sealing;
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
pub(in crate::generations) mod crashes;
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

fn publish_download(db: &Database, value: &str) -> Result<(GenerationHead, Vec<ManifestArtifact>)> {
    let (head, records) = publish_run(db, OutputGroup::Download, value, &[])?;
    let inputs = records[..2].iter().map(ManifestArtifact::from).collect();
    Ok((head, inputs))
}

fn publish_preprocess(db: &Database, value: &str) -> Result<(GenerationHead, ManifestArtifact)> {
    let (head, records) = publish_run(db, OutputGroup::Preprocess, value, &[])?;
    Ok((head, ManifestArtifact::from(&records[0])))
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
