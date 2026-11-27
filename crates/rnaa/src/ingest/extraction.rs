//! SRA producer selection and finite owned worker outcomes.
use anyhow::{Context, Result};
use rnaa_ingest::{
    download,
    extract::{ReadDemand, XsraOptions, extract_owned, selected_archive},
};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, RunRecord,
    jobs::{JobLease, JobOutcome},
};

pub(super) fn sra_selected(run: &RunRecord, config: &ProjectConfig) -> bool {
    download::sra_selected(run, config.download.prefer)
}

/// A metadata selection preserves progress and never reconstructs missing reads.
pub(super) fn select_source(
    lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: RunRecord,
) -> Result<()> {
    run_owned(lease, paths, config, &run, None)
}

/// Recovery chooses between decoding, restoration and a new download using
/// a verified physical archive. A catalog selection alone could name trash.
pub(super) fn archive_available(
    db: &Database,
    run: &RunRecord,
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<bool> {
    let Some((head, archive)) = selected_archive(db, run, config)? else {
        return Ok(false);
    };
    db.verify_present_generation_output(&head, &archive, fence)
}

pub(super) fn process(
    lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: RunRecord,
    cpu_budget: usize,
) -> Result<()> {
    run_owned(lease, paths, config, &run, Some(cpu_budget))
}

fn run_owned(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    decode_cpu: Option<usize>,
) -> Result<()> {
    let prepared = (|| {
        let missing = if decode_cpu.is_some() {
            "current SRA archive is unavailable or unverified; recover the selected download"
        } else {
            "selected archive is unavailable for source rebinding"
        };
        let (_, archive) = selected_archive(&lease.database(), run, config)?.context(missing)?;
        let mut options = XsraOptions::from_config(&config.extract)?;
        let demand = if let Some(cpu) = decode_cpu {
            options.max_cpu_threads = cpu.max(1).try_into()?;
            ReadDemand::Physical
        } else {
            ReadDemand::Evidence
        };
        Ok((archive, options, demand))
    })();
    let result = match prepared {
        Ok((archive, options, demand)) => {
            extract_owned(lease, paths, config, run, &archive, &options, demand).map(drop)
        }
        Err(error) => {
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    };
    if decode_cpu.is_some() {
        // A failed archive or tool ends this run while its siblings continue.
        if let Err(error) = result {
            tracing::warn!(run=%run.run_accession,%error,"SRA extraction failed; prior outputs preserved");
        }
        Ok(())
    } else {
        result
    }
}
