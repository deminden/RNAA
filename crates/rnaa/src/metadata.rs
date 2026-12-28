//! Canonical samplesheet projection from stored run metadata.
use anyhow::Result;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::samplesheet::{
    load_or_init_column_map,
    publication::{ConflictPolicy, PreparedPublication, recover_view},
};
use rnaa_storage::{Database, error::Condition};

pub(crate) fn cmd_refresh(
    paths: &ProjectPaths,
    db: &Database,
    policy: ConflictPolicy,
) -> Result<()> {
    use rnaa_storage::jobs::{JobLease, JobOutcome};
    let mut lease = JobLease::try_acquire(db, rnaa_storage::jobs::JobStage::Metadata, None, &[])?
        .ok_or_else(|| {
        Condition::ResourceRefused
            .with_message("metadata refresh requires the analysis/resolver to finish")
    })?;
    let result = refresh_owned(paths, &lease.database(), policy, true);
    lease.finish_result(result, |_| JobOutcome::Succeeded)?;
    recover_view(db, paths, policy, &db.job_fence())
}

pub(crate) fn refresh_samplesheet(paths: &ProjectPaths, db: &Database) -> Result<()> {
    let refreshed =
        match db.with_idle_analysis(|db| refresh_owned(paths, db, Default::default(), false)) {
            // Runs were added beside this command, and `rnaa resolve` writes the sheet.
            Err(error)
                if db.is_following_cohort()
                    && rnaa_storage::error::condition(&error)
                        == Some(rnaa_storage::error::Condition::InputChanged) =>
            {
                None
            }
            refreshed => refreshed?,
        };
    if refreshed.is_none() {
        tracing::info!("metadata refresh deferred while analysis/resolution is active");
    }
    Ok(())
}

fn refresh_owned(
    paths: &ProjectPaths,
    db: &Database,
    policy: ConflictPolicy,
    complete_attempt: bool,
) -> Result<()> {
    let (observed, runs) = rnaa_storage::cohorts::CohortSnapshot::capture(db)?;
    let artifacts = db.list_artifacts()?;
    let metadata_columns = db.list_metadata_columns()?;
    let column_map = load_or_init_column_map(&paths.column_map_path(), &metadata_columns)?;
    let publication =
        PreparedPublication::prepare(db, paths, &runs, &artifacts, &column_map, policy, &[])?;
    publication.verify_sources(paths)?;
    db.atomic(|db| {
        observed.verify_catalog(db)?;
        publication.commit_catalog_preverified(db)?;
        if complete_attempt {
            db.complete_owned_job(rnaa_storage::jobs::JobOutcome::Succeeded, None)?;
        }
        Ok(())
    })?;
    if !complete_attempt {
        recover_view(db, paths, policy, &db.job_fence())?;
    }
    Ok(())
}
