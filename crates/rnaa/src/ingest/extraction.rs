//! SRA producer selection and finite owned worker outcomes.
use crate::context::ProjectCtx;
use anyhow::{Context, Result};
use rnaa_ingest::layout::adopt;
use rnaa_ingest::quant::direct::{self, DirectMapping};
use rnaa_ingest::{
    download::{recover_inputs, replace_incomplete_archive},
    extract::{ExtractOptions, IncompleteSpot, ReadDemand, extract_owned, selected_archive},
};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, RunRecord, RunState, error,
    jobs::{JobLease, JobOutcome, JobStage},
};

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

/// Without a decoding budget, reuse source evidence and preserve run progress.
pub(super) fn process(
    lease: JobLease,
    ProjectCtx { db, paths, config }: ProjectCtx<'_>,
    run: &RunRecord,
    decode_cpu: Option<usize>,
    direct: Option<&DirectMapping>,
) -> Result<()> {
    let project = ProjectCtx::new(paths, db, config);
    let Err(error) = attempt(lease, project, run, decode_cpu, direct) else {
        return Ok(());
    };
    if decode_cpu.is_none() {
        return Err(error);
    }
    // A failed archive ends this run while its siblings continue.
    let mut failed = Some(error);
    if let Some(error) = &failed
        && adopt(db, config, run, error)?
        && let Some(run) = db.get_run_for_ingest(&run.run_accession)?
        && let Some(lease) = JobLease::try_acquire(
            db,
            JobStage::Extract,
            Some(&run.run_accession),
            &[RunState::ExtractPending],
        )?
    {
        failed = attempt(lease, project, &run, decode_cpu, direct).err();
    }
    if let Some(error) = failed {
        tracing::warn!(run=%run.run_accession,%error,"SRA extraction failed; prior outputs preserved");
    }
    Ok(())
}

fn attempt(
    mut lease: JobLease,
    ProjectCtx { db, paths, config }: ProjectCtx<'_>,
    run: &RunRecord,
    decode_cpu: Option<usize>,
    direct: Option<&DirectMapping>,
) -> Result<()> {
    let prepared = (|| {
        let missing = if decode_cpu.is_some() {
            "current SRA archive is unavailable or unverified; recover the selected download"
        } else {
            "selected archive is unavailable for source rebinding"
        };
        let (_, archive) = selected_archive(&lease.database(), run, config)?.context(missing)?;
        let mut options = ExtractOptions::from_config(&config.extract)?;
        let demand = if let Some(cpu) = decode_cpu {
            options.max_cpu_threads = cpu.max(1).try_into()?;
            options.least_pass_rate = rnaa_ingest::preprocess::least_pass_rate(config);
            options.direct = direct.filter(|_| direct::suits_run(run)).cloned();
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
    match result {
        Err(error) if decode_cpu.is_some() => match error::find::<IncompleteSpot>(&error) {
            Some(problem) if fetch_fastq(db, paths, config, run, problem)? => Ok(()),
            _ => Err(error),
        },
        result => result,
    }
}

/// Get the reads of an archive with incomplete spots from ENA, if it has them.
fn fetch_fastq(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    problem: &IncompleteSpot,
) -> Result<bool> {
    let run = &run.run_accession;
    if replace_incomplete_archive(db, run, problem)?.is_none() {
        return Ok(false);
    }
    // The download prints the reason.
    recover_inputs(db, paths, config, run)?;
    Ok(true)
}
