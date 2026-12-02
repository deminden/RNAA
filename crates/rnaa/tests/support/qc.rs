use anyhow::{Context, Result};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobStage},
};
use std::{
    fs,
    path::{Path, PathBuf},
};

pub fn publish_report(db: &Database, run: &str, raw: &Path, json: &str) -> Result<PathBuf> {
    let state = db
        .get_run_for_ingest(run)?
        .context("missing fixture run")?
        .state;
    let lease = JobLease::try_acquire(db, JobStage::Preprocess, Some(run), &[state])?
        .context("could not acquire preprocessing fixture lease")?;
    let owned = lease.database();
    let digest = "c".repeat(64);
    owned.set_job_request(&digest)?;
    let mut generation = Generation::begin(&owned, OutputGroup::Preprocess)?;
    let report = generation.head().preprocess_dir().join("fasterp.json");
    fs::create_dir_all(report.parent().unwrap())?;
    fs::write(&report, json)?;
    let input = ManifestArtifact::snapshot(ArtifactKind::FastqSingle.as_str(), raw)?;
    let kind = ArtifactKind::PreprocessReport;
    let witness = ManifestArtifact::snapshot(kind.as_str(), &report)?;
    generation.seal_with_inputs(std::slice::from_ref(&report), &digest, &[input])?;
    generation.commit(
        &[ArtifactRecord::local(
            db.project_id(),
            Some(run),
            kind,
            witness,
        )],
        |db| db.set_run_state(run, state, None),
    )?;
    Ok(report)
}
