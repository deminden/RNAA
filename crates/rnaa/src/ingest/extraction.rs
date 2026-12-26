//! SRA producer selection and finite owned worker outcomes.
use anyhow::{Context, Result};
use rnaa_ingest::{
    download::{recover_inputs, replace_incomplete_archive},
    extract::{IncompleteSpot, ReadDemand, XsraOptions, extract_owned, selected_archive},
};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, RunRecord, error,
    jobs::{JobLease, JobOutcome},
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
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    decode_cpu: Option<usize>,
) -> Result<()> {
    // The lease ends with the extraction, and a replacement needs the catalog.
    let db = Database::open(&paths.root)?;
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
        let result = match result {
            Err(error) => match error::find::<IncompleteSpot>(&error) {
                Some(problem) => fetch_fastq(&db, paths, config, run, problem)
                    .and_then(|done| if done { Ok(()) } else { Err(error) }),
                None => Err(error),
            },
            done => done,
        };
        if let Err(error) = result {
            tracing::warn!(run=%run.run_accession,%error,"SRA extraction failed; prior outputs preserved");
        }
        Ok(())
    } else {
        result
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
