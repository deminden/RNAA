//! SRA producer selection and finite owned worker outcomes.
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
};
use rnaa_stages::{
    download::ReqwestDownloader,
    extract::{XsraOptions, extract_owned, select_source_owned},
};

pub(super) fn sra_selected(run: &RunRecord, config: &ProjectConfig) -> bool {
    ReqwestDownloader.sra_selected(run, config.download.prefer)
}

/// A metadata selection preserves progress and never reconstructs missing reads.
pub(super) fn select_source(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: RunRecord,
) -> Result<()> {
    let prepared = (|| {
        let archive = archive(&lease.database(), &run, config)?
            .context("selected archive is unavailable for source rebinding")?;
        Ok((archive, XsraOptions::from_config(&config.extract)?))
    })();
    match prepared {
        Ok((archive, options)) => {
            select_source_owned(lease, paths, config, &run, &archive, &options).map(|_| ())
        }
        Err(error) => {
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    }
}

/// Discovery only. The owned publisher revalidates bytes, complete membership,
/// current settings and source selection before any decoded output can commit.
pub(super) fn archive(
    db: &Database,
    run: &RunRecord,
    config: &ProjectConfig,
) -> Result<Option<ManifestArtifact>> {
    let Some(head) = db.generation_head(OutputGroup::Download, &run.run_accession)? else {
        return Ok(None);
    };
    if head.request_sha256
        != ReqwestDownloader.source_request_digest(run, config.download.prefer)?
        || !db.verify_generation_head(&head)?
    {
        return Ok(None);
    }
    let files = db.generation_output_artifacts(&head)?;
    let archives = files
        .iter()
        .filter(|file| file.kind == "SRA")
        .collect::<Vec<_>>();
    Ok((archives.len() == 1
        && files
            .iter()
            .all(|file| matches!(file.kind.as_str(), "SRA" | "MANIFEST")))
    .then(|| archives[0].clone())
    .filter(|file| std::path::Path::new(&file.path).is_file()))
}

pub(super) fn process(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: RunRecord,
    cpu_budget: usize,
) -> Result<()> {
    let prepared = (|| {
        let archive = archive(&lease.database(), &run, config)?.context(
            "current SRA archive is unavailable or unverified; recover the selected download",
        )?;
        let mut options = XsraOptions::from_config(&config.extract)?;
        options.max_cpu_threads = cpu_budget.max(1).try_into()?;
        Ok((archive, options))
    })();
    let result = match prepared {
        Ok((archive, options)) => {
            extract_owned(lease, paths, config, &run, &archive, &options).map(|_| ())
        }
        Err(error) => {
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    };
    // A failed archive/tool is terminal for this invocation, not for its siblings.
    if let Err(error) = result {
        tracing::warn!(run=%run.run_accession,%error,"SRA extraction failed; prior outputs preserved");
    }
    Ok(())
}
