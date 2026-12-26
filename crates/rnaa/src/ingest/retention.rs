//! Owned retention of consumed FASTQs with durable removal evidence.
use anyhow::{Context, Result};
use rnaa_storage::config::{FastqRetention, ProjectConfig};
use rnaa_storage::jobs::{JobLease, JobOutcome};
use rnaa_storage::model::ArtifactKind;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ManifestArtifact};
use serde_json::json;
use std::fs;
use std::io::ErrorKind;
use std::path::Path;

/// Files that the user keeps outside the project are never deleted.
fn belongs_to_project(root: &Path, file: &rnaa_storage::ArtifactRecord) -> bool {
    let path = Path::new(&file.path);
    path.starts_with(root) || fs::canonicalize(root).is_ok_and(|root| path.starts_with(root))
}

fn should_prune(policy: FastqRetention, kind: ArtifactKind) -> bool {
    match policy {
        FastqRetention::Both => false,
        FastqRetention::Original => kind.is_trimmed_fastq(),
        FastqRetention::Trimmed => kind.is_raw_fastq(),
        FastqRetention::None => kind.is_raw_fastq() || kind.is_trimmed_fastq(),
    }
}

pub(crate) fn run_fastq_retention(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run_accession: &str,
) -> Result<()> {
    // Explicit reversible FASTQ cleanup takes precedence over permanent retention.
    if matches!(
        config.quant.cleanup,
        rnaa_storage::CleanupMode::Fastq | rnaa_storage::CleanupMode::All
    ) && config.quant.cleanup_on != rnaa_storage::CleanupWhen::Never
    {
        return Ok(());
    }
    let retention = config.quant.fastq_retention;
    if retention == FastqRetention::Both
        || !db
            .list_artifacts_for_run(Some(run_accession))?
            .iter()
            .any(|artifact| {
                should_prune(retention, artifact.kind) && belongs_to_project(&paths.root, artifact)
            })
    {
        return Ok(());
    }
    let Some(mut lease) = JobLease::try_acquire(
        db,
        rnaa_storage::jobs::JobStage::Retention,
        Some(run_accession),
        &[RunState::QuantDone],
    )?
    else {
        // A replacement producer owns the resource; reconciliation will retry the
        // policy against its committed result, never against this older snapshot.
        return Ok(());
    };
    let owned = lease.database();
    let result = apply_fastq_retention(&owned, paths, config, run_accession);
    lease.finish_result(result, |_| JobOutcome::Succeeded)
}

fn apply_fastq_retention(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run_accession: &str,
) -> Result<()> {
    let retention = config.quant.fastq_retention;
    let selected = db
        .list_artifacts_for_run(Some(run_accession))?
        .iter()
        .filter(|artifact| {
            should_prune(retention, artifact.kind) && belongs_to_project(&paths.root, artifact)
        })
        .map(ManifestArtifact::from)
        .collect::<Vec<_>>();
    if selected.is_empty() {
        return Ok(());
    }
    let present = db.authorize_fastq_retention(run_accession, &selected, |manifest| {
        let digest = rnaa_storage::fingerprint::StageRequest::new(
            "retention",
            1,
            json!({ "policy": retention }),
        )
        .with_dependencies(std::collections::BTreeMap::from([(
            "quant_manifest".into(),
            manifest.into(),
        )]))
        .digest()?;
        db.set_job_request(&digest)
    })?;
    let fence = db.job_fence();
    let mut deleted = Vec::new();
    for (artifact, present) in selected.into_iter().zip(present) {
        let source = Path::new(&artifact.path);
        if present {
            artifact.require_current(
                &fence,
                format_args!("retention input changed before removal: {}", artifact.path),
            )?;
            fs::remove_file(source)
                .with_context(|| format!("failed to permanently delete {}", source.display()))?;
        }
        db.delete_artifact(&artifact.path)?;
        if present {
            prune_empty_parent_dirs(source, &paths.root)?;
            deleted.push(artifact.path);
        }
    }
    db.append_event(
        "retention",
        Some(run_accession),
        "FASTQ retention policy applied",
        json!({
            "policy": retention,
            "deleted": deleted,
        }),
    )?;
    Ok(())
}

fn prune_empty_parent_dirs(path: &Path, stop_at: &Path) -> Result<()> {
    let mut current = path.parent();
    while let Some(dir) = current {
        if dir == stop_at || !dir.starts_with(stop_at) {
            break;
        }
        match fs::remove_dir(dir) {
            Ok(()) => (),
            Err(err) if err.kind() == ErrorKind::DirectoryNotEmpty => break,
            Err(err) if err.kind() == ErrorKind::NotFound => (),
            Err(err) => {
                return Err(err)
                    .with_context(|| format!("failed to prune empty dir {}", dir.display()));
            }
        }
        current = dir.parent();
    }
    Ok(())
}
