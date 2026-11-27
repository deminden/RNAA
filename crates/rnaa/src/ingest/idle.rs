//! Retry brief reconciliation/observation locks without waiting on a live worker.
use anyhow::{Result, bail};
use rnaa_storage::{Database, ProjectConfig};
use std::time::{Duration, Instant};
#[cfg(test)]
mod tests;

pub(super) fn retry<T>(
    db: &Database,
    config: &ProjectConfig,
    run: Option<&str>,
    operation: impl FnMut() -> Result<Option<T>>,
) -> Result<Option<T>> {
    retry_observing(db, config, run, operation, |_| {})
}

pub(super) fn retry_observing<T>(
    db: &Database,
    config: &ProjectConfig,
    run: Option<&str>,
    mut operation: impl FnMut() -> Result<Option<T>>,
    mut observe: impl FnMut(rnaa_storage::jobs::JobAttempt),
) -> Result<Option<T>> {
    let started = Instant::now();
    loop {
        db.check_job()?;
        if let Some(value) = operation()? {
            return Ok(Some(value));
        }
        let latest = match run {
            Some(run) => db.latest_run_job(run)?,
            None => db.latest_analysis_job()?,
        };
        // A durable producer is followed by the scheduler's ownership rules,
        // rather than delaying other ready work behind its execution or lease.
        if let Some(job) = latest.filter(|job| job.state == "RUNNING") {
            observe(job);
            return Ok(None);
        }
        if started.elapsed() >= Duration::from_secs(config.resources.wait_seconds) {
            bail!(
                "reconciliation timed out waiting for a temporary catalog owner; retry after the other observer finishes"
            );
        }
        std::thread::sleep(Duration::from_millis(25));
    }
}

pub(super) fn run_observing<T>(
    db: &Database,
    config: &ProjectConfig,
    run: &str,
    mut operation: impl FnMut(&Database) -> Result<T>,
    observe: impl FnMut(rnaa_storage::jobs::JobAttempt),
) -> Result<Option<T>> {
    retry_observing(
        db,
        config,
        Some(run),
        || db.with_idle_run(run, &mut operation),
        observe,
    )
}
