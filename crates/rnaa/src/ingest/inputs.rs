//! Registered FASTQ lookup and recovery of interrupted ingest work.
use anyhow::Result;
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::model::{ArtifactKind, ArtifactRecord, VerifiedFile};
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ManifestArtifact, RunRecord};
use serde_json::json;

fn needs_download_reconciliation(state: RunState) -> bool {
    !matches!(
        state,
        RunState::Verified
            | RunState::PreprocessRunning
            | RunState::PreprocessDone
            | RunState::PreprocessFailed
            | RunState::QuantRunning
            | RunState::QuantDone
            | RunState::QuantFailed
            | RunState::Cleaned
    )
}

pub(crate) fn reconcile_verified_download_state(db: &Database) -> Result<()> {
    reconcile_verified_download_runs(db, &db.list_active_runs_for_progress()?)
}

pub(crate) fn reconcile_verified_download_runs(db: &Database, runs: &[RunRecord]) -> Result<()> {
    let candidates = runs
        .iter()
        .filter(|run| needs_download_reconciliation(run.state));
    let registered = db.runs_with_artifacts(
        candidates.clone().map(|run| run.run_accession.as_str()),
        &[
            ArtifactKind::Sra,
            ArtifactKind::FastqSingle,
            ArtifactKind::FastqR1,
            ArtifactKind::FastqR2,
        ],
    )?;
    let mut reconciled = 0_u64;
    for queued in candidates.filter(|run| registered.contains(&run.run_accession)) {
        let run = &queued.run_accession;
        db.with_idle_run(run, |db| {
            if !db
                .run_state(run)?
                .is_some_and(needs_download_reconciliation)
            {
                return Ok(());
            }
            let artifacts = db.list_artifacts_for_run(Some(run))?;
            let state = if artifacts
                .iter()
                .any(|artifact| artifact.kind.is_raw_fastq())
            {
                RunState::Verified
            } else if artifacts.iter().any(|file| file.kind == ArtifactKind::Sra) {
                RunState::ExtractPending
            } else {
                return Ok(());
            };
            db.set_run_state(run, state, None)?;
            reconciled += 1;
            Ok(())
        })?;
    }
    if reconciled > 0 {
        db.append_event(
            "download",
            None,
            "download state reconciled from existing artifacts",
            json!({ "runs_reconciled": reconciled }),
        )?;
    }
    Ok(())
}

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

pub(crate) fn has_pending_download_runs(db: &Database) -> Result<bool> {
    Ok(db.list_active_runs_for_progress()?.iter().any(|run| {
        matches!(
            run.state,
            RunState::Resolved | RunState::Downloading | RunState::Downloaded
        )
    }))
}

pub(super) struct RegisteredFastqs {
    pub all: Vec<VerifiedFile>,
    raw_len: usize,
}

impl RegisteredFastqs {
    pub fn from_records(
        db: &Database,
        run: &str,
        preprocess: bool,
        artifacts: &[ArtifactRecord],
    ) -> Result<Self> {
        let mut all = raw_fastqs(db, run, artifacts)?;
        let raw_len = all.len();
        if preprocess {
            all.extend(fastqs_by_kind(artifacts, &ArtifactKind::TRIMMED_FASTQS));
        }
        Ok(Self { all, raw_len })
    }

    pub fn raw(&self) -> &[VerifiedFile] {
        &self.all[..self.raw_len]
    }

    pub fn trimmed(&self) -> &[VerifiedFile] {
        &self.all[self.raw_len..]
    }

    pub fn mapping_reads(&self) -> &[VerifiedFile] {
        if self.trimmed().is_empty() {
            self.raw()
        } else {
            self.trimmed()
        }
    }
}

pub(super) fn load_quant_fastqs(
    db: &Database,
    run: &str,
    preprocess: bool,
) -> Result<RegisteredFastqs> {
    RegisteredFastqs::from_records(db, run, preprocess, &db.list_artifacts_for_run(Some(run))?)
}

pub(crate) fn load_trimmed_fastq_artifacts(db: &Database, run: &str) -> Result<Vec<VerifiedFile>> {
    Ok(fastqs_by_kind(
        &db.list_artifacts_for_run(Some(run))?,
        &ArtifactKind::TRIMMED_FASTQS,
    ))
}

pub(crate) fn load_raw_fastq_artifacts(db: &Database, run: &str) -> Result<Vec<VerifiedFile>> {
    raw_fastqs(db, run, &db.list_artifacts_for_run(Some(run))?)
}

fn raw_fastqs(db: &Database, run: &str, artifacts: &[ArtifactRecord]) -> Result<Vec<VerifiedFile>> {
    let mut files = fastqs_by_kind(artifacts, &ArtifactKind::RAW_FASTQS);
    // A subsequent direct-FASTQ download supersedes extracted reads. Ignore
    // only the other authenticated producer's registrations, never unknown lanes.
    if let Some((_, download)) = db.selected_generation_outputs(OutputGroup::Download, run)?
        && download.iter().any(ManifestArtifact::is_raw_fastq)
        && let Some((_, old)) = db.selected_generation_outputs(OutputGroup::Extract, run)?
    {
        files.retain(|file| {
            !old.iter()
                .any(|prior| std::path::Path::new(&prior.path) == file.path)
        });
    }
    Ok(files)
}

fn fastqs_by_kind(artifacts: &[ArtifactRecord], kinds: &[ArtifactKind]) -> Vec<VerifiedFile> {
    let mut verified = artifacts
        .iter()
        .filter(|artifact| kinds.contains(&artifact.kind))
        .map(|artifact| VerifiedFile::from_record(artifact, "artifact_db"))
        .collect::<Vec<_>>();
    verified.sort_by(|left, right| left.path.cmp(&right.path));
    verified
}

#[cfg(test)]
mod tests {
    use super::reconcile_verified_download_state;
    use rnaa_storage::config::ProjectConfig;
    use rnaa_storage::model::{ArtifactKind, ArtifactRecord, LibraryLayout, RunRecord};
    use rnaa_storage::state::RunState;
    use rnaa_storage::{Database, ManifestArtifact, ProjectPaths};
    use std::fs;
    use tempfile::TempDir;

    #[test]
    fn reconciles_existing_raw_artifacts_back_to_verified() {
        let temp = TempDir::new().expect("failed to create tempdir");
        let root = temp.path();
        let config = ProjectConfig::default();
        let db = Database::create(root, &config).expect("failed to create database");
        let paths = ProjectPaths::new(root);
        let project_id = db.project().expect("failed to load project").project_id;
        let run = RunRecord {
            sample_accession: Some("SAMP1".to_string()),
            experiment_accession: Some("EXP1".to_string()),
            instrument_platform: Some("ILLUMINA".to_string()),
            instrument_model: Some("TEST".to_string()),
            ..RunRecord::new(
                project_id.clone(),
                "SRPTEST",
                "RUN1",
                LibraryLayout::Single,
                RunState::Resolved,
            )
        };
        db.upsert_run(&run).expect("failed to upsert run");

        let raw_dir = paths.raw_run_dir("RUN1");
        fs::create_dir_all(&raw_dir).expect("failed to create raw dir");
        let fastq = raw_dir.join("RUN1.fastq");
        fs::write(&fastq, b"@r1\nACGT\n+\n!!!!\n").expect("failed to write fastq");
        db.record_artifact(&ArtifactRecord::local(
            &project_id,
            Some("RUN1"),
            ArtifactKind::FastqSingle,
            ManifestArtifact::snapshot("FASTQ_SINGLE", &fastq).expect("failed to witness fastq"),
        ))
        .expect("failed to record artifact");

        reconcile_verified_download_state(&db).expect("failed to reconcile download state");

        let run = db
            .list_runs()
            .expect("failed to list runs")
            .into_iter()
            .find(|item| item.run_accession == "RUN1")
            .expect("missing run");
        assert_eq!(run.state, RunState::Verified);
    }
}
