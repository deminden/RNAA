//! Registered FASTQ lookup and recovery of interrupted ingest work.
use anyhow::Result;
use rnaa_storage::model::{ArtifactKind, ArtifactRecord};
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ManifestArtifact};

pub(crate) fn recover_interrupted_work(db: &Database) -> Result<()> {
    if !db.recover_input_cleanup()? {
        anyhow::bail!(
            "pending input cleanup is in use; retry storage files gc --apply after readers finish"
        );
    }
    db.recover_jobs()?;
    db.recover_generations()?;
    Ok(())
}

pub(crate) fn has_new_runs(db: &Database) -> Result<bool> {
    let runs = db.list_active_runs_for_progress()?;
    Ok(runs.iter().any(|run| run.state == RunState::Resolved))
}

pub(crate) fn has_pending_download_runs(db: &Database) -> Result<bool> {
    Ok(db
        .list_active_runs_for_progress()?
        .iter()
        .any(|run| matches!(run.state, RunState::Resolved | RunState::Downloading)))
}

pub(super) struct RegisteredFastqs {
    pub all: Vec<ManifestArtifact>,
    raw_len: usize,
}

pub(super) fn present_read_witness<'a>(
    outputs: &'a [ManifestArtifact],
    file: &ManifestArtifact,
) -> Option<&'a ManifestArtifact> {
    let witness = outputs
        .iter()
        .find(|output| output.kind == file.kind && output.path() == file.path())?;
    file.path().is_file().then_some(witness)
}

impl RegisteredFastqs {
    pub fn load(db: &Database, run: &str, preprocess: bool) -> Result<Self> {
        let artifacts = registered_quant_inputs(db, run, preprocess, &[])?;
        Ok(Self::from_records(preprocess, &artifacts))
    }

    pub fn from_records(preprocess: bool, artifacts: &[ArtifactRecord]) -> Self {
        let mut all = fastqs_by_kind(artifacts, &ArtifactKind::RAW_FASTQS);
        let raw_len = all.len();
        if preprocess {
            all.extend(fastqs_by_kind(artifacts, &ArtifactKind::TRIMMED_FASTQS));
        }
        Self { all, raw_len }
    }

    pub fn raw(&self) -> &[ManifestArtifact] {
        &self.all[..self.raw_len]
    }

    pub fn trimmed(&self) -> &[ManifestArtifact] {
        &self.all[self.raw_len..]
    }

    pub fn mapping_reads(&self) -> &[ManifestArtifact] {
        if self.trimmed().is_empty() {
            self.raw()
        } else {
            self.trimmed()
        }
    }
}

pub(super) fn registered_quant_inputs(
    db: &Database,
    run: &str,
    preprocess: bool,
    additional: &[ArtifactKind],
) -> Result<Vec<ArtifactRecord>> {
    let trimmed = preprocess.then_some(&ArtifactKind::TRIMMED_FASTQS);
    let roles = ArtifactKind::RAW_FASTQS
        .iter()
        .chain(trimmed.into_iter().flatten());
    db.run_artifacts_by_kind([run], roles.chain(additional))
}

pub(crate) fn load_trimmed_fastq_artifacts(
    db: &Database,
    run: &str,
) -> Result<Vec<ManifestArtifact>> {
    let roles = &ArtifactKind::TRIMMED_FASTQS;
    Ok(fastqs_by_kind(
        &db.run_artifacts_by_kind([run], roles)?,
        roles,
    ))
}

pub(crate) fn load_raw_fastq_artifacts(db: &Database, run: &str) -> Result<Vec<ManifestArtifact>> {
    Ok(RegisteredFastqs::load(db, run, false)?.all)
}

fn fastqs_by_kind(artifacts: &[ArtifactRecord], kinds: &[ArtifactKind]) -> Vec<ManifestArtifact> {
    let mut verified = artifacts
        .iter()
        .filter(|artifact| kinds.contains(&artifact.kind))
        .map(ManifestArtifact::from)
        .collect::<Vec<_>>();
    verified.sort_by(|left, right| left.path().cmp(right.path()));
    verified
}
