mod attempt;
use attempt::*;
mod selection;
pub use selection::*;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;
use std::time::Duration;

use anyhow::{Context, Result, bail};
use rnaa_storage::Database;
use rnaa_storage::Fence;
use rnaa_storage::config::{DownloadPreference, ProjectConfig};
use rnaa_storage::error::Condition;
use rnaa_storage::fingerprint::StageRequest;
use rnaa_storage::generations::{Generation, OutputGroup};
use rnaa_storage::jobs::{JobLease, JobOutcome, JobStage, lifecycle};
use rnaa_storage::layout::LayoutChange;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, RemoteFile, RemoteFileKind, RunRecord};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::resources::{ExecutionResources, ReservationOwner};
use rnaa_storage::state::RunState;
use rnaa_storage::util::{now_rfc3339, sanitize_basename, write_json_pretty_fenced};
use serde_json::json;
use std::borrow::Cow;
use tracing::warn;
mod files;
mod incomplete;
mod live;
mod pipeline;
mod publication;
mod resources;
mod reuse;
mod storage;
mod worker;
use crate::config_observation::ConfigObservation;
use crate::http_transfer::{Connections, Refused};
use crate::resolver::EnaResolver;
use files::{CachedFile, artifact_kind, verify_existing_or_download};
pub(crate) use incomplete::ena_spots;
pub use incomplete::replace_incomplete_archive;
pub(crate) use incomplete::{keep_replacements, record_failed_lookup};
pub use live::LiveSpeed;

type DownloadObservation = ConfigObservation<DownloadPreference>;

fn observe_download(db: &Database, fence: &Fence<'_>) -> Result<DownloadObservation> {
    ConfigObservation::capture(
        db,
        &db.catalog_config()?,
        |config| config.download.prefer,
        "download preference",
        fence,
    )
}
pub use pipeline::Pipeline;
pub(crate) use storage::wait as wait_for_active_storage;
pub use worker::{DownloadWorker, FailedRuns, run_worker, spawn_worker, spawn_worker_for};

const DOWNLOAD_READY: &[RunState] = &[RunState::Resolved, RunState::DownloadFailed];

/// Recover one requested run through the normal owned, resumable publisher.
pub fn recover_inputs(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &str,
) -> Result<()> {
    let selected = db
        .get_run_for_ingest(run)?
        .context("recovery run disappeared")?;
    if !fastq_recovery_available(&selected, config.download.prefer)
        && !sra_recovery_available(&selected, config.download.prefer)
    {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "no complete downloadable FASTQ/SRA group for {run}; restore/register original reads or resolve a supported source"
        )));
    }
    process_run_controlled(
        db,
        paths,
        config,
        run,
        &worker::Control::default(),
        &Shared::new(config, None),
    )?;
    while db.run_state(run)? == Some(RunState::Downloading) {
        db.recover_jobs()?;
        thread::sleep(Duration::from_millis(200));
    }
    if !db.run_state(run)?.is_some_and(|state| {
        matches!(
            state,
            RunState::Verified
                | RunState::ExtractPending
                | RunState::PreprocessDone
                | RunState::QuantRunning
                | RunState::QuantDone
        )
    }) {
        bail!(
            "input recovery for {run} did not complete; inspect its current attempt/error and retry"
        );
    }
    Ok(())
}

fn process_run_controlled(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &str,
    control: &worker::Control,
    shared: &Shared,
) -> Result<()> {
    control.check()?;
    if !db.run_is_active(run)? {
        return Ok(());
    }
    let _fetching = rnaa_runtime::usage::arrivals::Fetching::begin(run);
    let mut attempts = 1..=3;
    loop {
        let result = attempt_run(db, paths, config, run, control, shared);
        if let (Err(error), Some(attempt)) = (&result, attempts.next()) {
            // One FASTQ file can turn out to be single reads and then joined mates.
            if let Some(stored) = db.get_run_for_ingest(run)?
                && crate::layout::adopt(db, config, &stored, error)?
            {
                continue;
            }
            if config.download.fallback
                && let Some(refused) = rnaa_storage::error::find::<Refused>(error)
                && matches!(refused.status, 403 | 404 | 410)
                && incomplete::replace_refused(db, run, refused, || {
                    let fence = Fence::for_probe(control);
                    let id = format!("fallback-{attempt}");
                    EnaResolver::find_archive(config, paths, &id, run, &fence)
                })?
            {
                continue;
            }
        }
        return result;
    }
}

fn attempt_run(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &str,
    control: &worker::Control,
    shared: &Shared,
) -> Result<()> {
    let Some(mut lease) = JobLease::try_acquire(db, JobStage::Download, Some(run), DOWNLOAD_READY)?
    else {
        return Ok(());
    };
    let _registration = control.register(db, &lease)?;
    let owned = lease.database();
    let result = (|| {
        if control.is_stopped() {
            // Stop may win just after registration but before its durable
            // cancellation snapshot reaches this attempt. Record the fence
            // before returning a local shutdown error and closing the job.
            db.cancel_job(lease.attempt_id())?;
            control.check()?;
        }
        process_run_owned(&owned, paths, config, run, lease.attempt_id(), shared)
    })();
    if let Err(error) = &result {
        let _ = lifecycle::fail_run(&owned, run, JobStage::Download, error);
    }
    lease.finish_result(result, |_| JobOutcome::Succeeded)
}

fn process_run_owned(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    queued: &str,
    attempt_id: &str,
    shared: &Shared,
) -> Result<()> {
    let run = db
        .get_run_for_ingest(queued)?
        .context("claimed download run disappeared")?;
    let fence = &db.job_fence();
    let attempt = Attempt::capture(db, paths, config, &run, fence)?;
    if attempt.try_reuse(fence)? {
        return Ok(());
    }
    crate::layout::check_listing(db, config, &run, &attempt.remotes)?;
    let measurement = rnaa_runtime::metrics::Measurement::start();
    let admission = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            fs::canonicalize(&paths.root)?,
            "download",
            attempt_id,
            Some(&run.run_accession),
        ),
    )?;
    // With a pipeline, the worker waited before it claimed the run.
    if shared.pipeline.is_none() {
        storage::wait(db, paths, config, &admission, &run.run_accession, fence)?;
    }
    // Source selection can change while the storage gate is waiting. Refuse
    // stale work before HTTP as well as at the final publication fence.
    fence.poll()?;
    attempt.verify_current(db, fence)?;
    let source = SourceChoice::recorded(db, &run, config.download.prefer)?;
    if source.used != source.preferred && !config.download.fallback {
        let reason = source.reason.as_deref().unwrap_or("it is not listed");
        return Err(rnaa_storage::error::needs(
            Condition::InvalidInput.with_message(format_args!(
                "the preferred source does not have this run, and download.fallback or --no-fallback forbids the other one ({reason})"
            )),
            rnaa_storage::error::Need::Setting("download.fallback"),
        ));
    }
    if let Some(reason) = &source.reason {
        // The log has it too, but a dropped preference should not need the log.
        let line = format!("{}: {reason}", run.run_accession);
        eprintln!("note: {line}");
        warn!("{line}");
    }
    if attempt.remotes.is_empty()
        && let Some(lookup) = incomplete::failed_lookup(db, &run)?
    {
        let message = format!("no file is listed for this run: {}", lookup.reason);
        return Err(match lookup.failure.class {
            rnaa_storage::error::FailureClass::PermanentData => {
                Condition::InvalidInput.with_message(message)
            }
            _ => anyhow::anyhow!(message),
        });
    }
    db.append_event(
        "download",
        Some(&run.run_accession),
        "download started",
        json!({"prefer":config.download.prefer, "method":"reqwest", "source":source}),
    )?;
    let transfer = paths.download_transfer_dir(&run.run_accession, &attempt.digest);
    let cached = attempt.download_files(&transfer, &admission, &shared.connections, fence)?;
    attempt.publish(&transfer, cached, &admission, &measurement, fence)
}

fn reconcile_completed(
    db: &Database,
    config: &ProjectConfig,
    deep: bool,
    control: &worker::Control,
) -> Result<()> {
    let fence = Fence::for_probe(control);
    db.with_idle_analysis(|db| {
        for queued in db.list_active_runs_for_progress()? {
            control.check()?;
            if queued.state == RunState::Downloading || DOWNLOAD_READY.contains(&queued.state) {
                continue;
            }
            db.with_idle_run(&queued.run_accession, |db| {
                let Some(selected) =
                    db.selected_generation(OutputGroup::Download, &queued.run_accession)?
                else {
                    return Ok(());
                };
                let Some(run) = db.get_run_for_ingest(&queued.run_accession)? else {
                    return Ok(());
                };
                if selected.head().request_sha256
                    == download_request(&run, config.download.prefer).digest()?
                    && (!deep || selected.verify_payload(db, &fence)?)
                {
                    return Ok(());
                }
                control.check()?;
                let reason =
                    "download source selection or verified generation changed; redownload required";
                db.atomic(|db| {
                    db.set_run_state(&run.run_accession, RunState::Resolved, Some(reason))?;
                    db.invalidate_analysis(rnaa_storage::AnalysisInvalidation::Existing, reason)?;
                    db.append_event(
                        "download",
                        Some(&run.run_accession),
                        "completed download invalidated",
                        json!({"reason":reason}),
                    )
                })
            })?;
        }
        Ok(())
    })?;
    Ok(())
}

/// What the workers of one command have in common.
struct Shared {
    connections: Arc<Connections>,
    pipeline: Option<Arc<Pipeline>>,
}

impl Shared {
    fn new(config: &ProjectConfig, pipeline: Option<Arc<Pipeline>>) -> Self {
        Self {
            connections: Connections::new(&config.download),
            pipeline,
        }
    }
}

#[derive(PartialEq, Eq, serde::Serialize)]
struct DownloadOptions<'a> {
    layout: rnaa_storage::LibraryLayout,
    preference: DownloadPreference,
    files: Vec<Cow<'a, RemoteFile>>,
}

type DownloadRequest<'a> = StageRequest<DownloadOptions<'a>>;

fn download_request(run: &RunRecord, preference: DownloadPreference) -> DownloadRequest<'_> {
    DownloadOptions::request(
        run.library_layout,
        preference,
        select_remote_files(run, preference),
    )
}

impl<'a> DownloadOptions<'a> {
    fn request(
        layout: rnaa_storage::LibraryLayout,
        preference: DownloadPreference,
        files: Vec<&'a RemoteFile>,
    ) -> DownloadRequest<'a> {
        // An archive is the same download for each layout. The request of a run
        // whose archive gave another layout stays that of the declared one, so
        // the archive is not downloaded again.
        let declared = files.iter().find_map(|file| {
            let change = file.layout_change.as_ref()?;
            (file.kind == RemoteFileKind::Sra).then_some(change.evidence.declared_layout)
        });
        let layout = declared.unwrap_or(layout);
        let mut files: Vec<Cow<'a, RemoteFile>> = files
            .into_iter()
            .map(|file| {
                if file.layout_change.is_none() {
                    Cow::Borrowed(file)
                } else {
                    Cow::Owned(RemoteFile {
                        layout_change: None,
                        ..file.clone()
                    })
                }
            })
            .collect();
        files.sort_by(|a, b| a.basename.cmp(&b.basename).then(a.url.cmp(&b.url)));
        StageRequest::new(
            "download",
            2,
            Self {
                layout,
                preference,
                files,
            },
        )
    }
}

#[cfg(test)]
mod tests;
