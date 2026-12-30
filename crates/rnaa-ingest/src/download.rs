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

fn complete_fastq_group(layout: rnaa_storage::LibraryLayout, files: &[&RemoteFile]) -> bool {
    if layout == rnaa_storage::LibraryLayout::PairedJoined {
        return matches!(files, [file] if file.kind == RemoteFileKind::FastqJoined);
    }
    ArtifactKind::raw_fastq_layout(files.iter().map(|file| artifact_kind(file).as_str()))
        == Some(layout)
}

pub fn fastq_recovery_available(run: &RunRecord, preference: DownloadPreference) -> bool {
    let files = select_remote_files(run, preference);
    complete_fastq_group(run.library_layout, &files)
}

/// Whether the reads come out of one downloaded file: an SRA archive, or a FASTQ
/// file with joined mates. This holds for unsupported layouts too, so that callers
/// report them instead of silently skipping the run.
pub fn sra_selected(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        select_remote_files(run, preference).as_slice(),
        [file] if matches!(file.kind, RemoteFileKind::Sra | RemoteFileKind::FastqJoined)
    )
}

/// Whether the selected file is a FASTQ file with joined mates.
pub(crate) fn joined_fastq_selected(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        select_remote_files(run, preference).as_slice(),
        [file] if file.kind == RemoteFileKind::FastqJoined
    )
}

pub fn sra_recovery_available(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        run.library_layout,
        rnaa_storage::LibraryLayout::Single
            | rnaa_storage::LibraryLayout::Paired
            | rnaa_storage::LibraryLayout::PairedJoined
    ) && sra_selected(run, preference)
}

pub fn source_request_digest(run: &RunRecord, preference: DownloadPreference) -> Result<String> {
    download_request(run, preference).digest()
}

/// The preference that the run was downloaded with, if it is not `configured`.
pub fn other_preference(
    db: &Database,
    run: &RunRecord,
    configured: DownloadPreference,
) -> Result<Option<DownloadPreference>> {
    let Some(head) = db.generation_head(OutputGroup::Download, &run.run_accession)? else {
        return Ok(None);
    };
    let other = match configured {
        DownloadPreference::Fastq => DownloadPreference::Sra,
        DownloadPreference::Sra => DownloadPreference::Fastq,
    };
    Ok(
        (source_request_digest(run, configured)? != head.request_sha256
            && source_request_digest(run, other)? == head.request_sha256)
            .then_some(other),
    )
}

pub(crate) fn same_source_request(
    expected: &RunRecord,
    current: &RunRecord,
    preference: DownloadPreference,
) -> bool {
    expected.library_layout == current.library_layout
        && (expected.remote_files == current.remote_files
            || download_request(expected, preference).parameters
                == download_request(current, preference).parameters)
}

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

/// The kind of source that a run's reads come from, and why it is not the
/// preferred one.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct SourceChoice {
    pub preferred: DownloadPreference,
    pub used: DownloadPreference,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
}

impl SourceChoice {
    /// The choice with what an earlier decoding of the archive found.
    fn recorded(db: &Database, run: &RunRecord, preferred: DownloadPreference) -> Result<Self> {
        let mut choice = Self::of(run, preferred);
        if let Some(reason) = incomplete::replacement_reason(db, run)? {
            choice.reason = Some(reason);
        } else if choice.reason.is_some()
            && preferred == DownloadPreference::Sra
            && let Some(lookup) = incomplete::failed_lookup(db, run)?
        {
            choice.reason = Some(format!(
                "using the FASTQ files from ENA, although the SRA archive is preferred: {}",
                lookup.reason
            ));
        }
        Ok(choice)
    }

    pub fn of(run: &RunRecord, preferred: DownloadPreference) -> Self {
        let files = select_remote_files(run, preferred);
        let used = if files.iter().any(|file| file.kind == RemoteFileKind::Sra) {
            DownloadPreference::Sra
        } else {
            DownloadPreference::Fastq
        };
        let reason = (used != preferred && !files.is_empty()).then(|| match preferred {
            DownloadPreference::Fastq => format!(
                "using the SRA archive, although FASTQ is preferred: {}",
                fastq_problem(run)
            ),
            DownloadPreference::Sra => "using FASTQ files, although the SRA archive is preferred: no public archive with full base qualities is listed".into(),
        });
        Self {
            preferred,
            used,
            reason,
        }
    }
}

/// Why the FASTQ files that ENA lists cannot be used for the run's layout.
fn fastq_problem(run: &RunRecord) -> String {
    let layout = run.library_layout;
    let count = run
        .remote_files
        .iter()
        .filter(|file| file.kind.is_fastq())
        .count();
    match count {
        0 => "ENA lists no FASTQ file".into(),
        1 => format!(
            "ENA lists one FASTQ file, which does not fit the layout {layout}{}",
            joined_hint(run)
        ),
        3 if layout == rnaa_storage::LibraryLayout::Paired => {
            "ENA lists three FASTQ files: two with mates and one with reads that lost their mate"
                .into()
        }
        _ => format!("ENA lists {count} FASTQ files, which do not fit the layout {layout}"),
    }
}

/// One FASTQ file for a run that is declared paired can hold joined mates.
fn joined_hint(run: &RunRecord) -> &'static str {
    let mut fastqs = run.remote_files.iter().filter(|file| file.kind.is_fastq());
    if run.library_layout == rnaa_storage::LibraryLayout::Paired
        && fastqs
            .next()
            .is_some_and(|file| file.kind == RemoteFileKind::Fastq)
        && fastqs.next().is_none()
    {
        ". One FASTQ file is listed for this paired run. If it has all reads of one mate and then all of the other (joined mates), set library_layout to PAIRED_JOINED in a metadata table to use it"
    } else {
        ""
    }
}

/// The remote files selected by this downloader for the run and preference.
pub fn select_remote_files(run: &RunRecord, preference: DownloadPreference) -> Vec<&RemoteFile> {
    let fastqs = run
        .remote_files
        .iter()
        .filter(|file| file.kind.is_fastq())
        .collect::<Vec<_>>();
    let sras = run
        .remote_files
        .iter()
        .filter(|file| file.kind == RemoteFileKind::Sra)
        .collect::<Vec<_>>();

    match preference {
        DownloadPreference::Fastq if complete_fastq_group(run.library_layout, &fastqs) => fastqs,
        DownloadPreference::Sra if !sras.is_empty() => sras,
        DownloadPreference::Fastq if !sras.is_empty() => sras,
        _ if !fastqs.is_empty() => fastqs,
        _ => run.remote_files.iter().collect(),
    }
}

/// Download and quantify runs in this order.
pub fn sort_runs(runs: &mut [RunRecord], config: &ProjectConfig) {
    if config.download.order == rnaa_storage::config::RunOrder::Largest {
        runs.sort_by_cached_key(|run| {
            (
                std::cmp::Reverse(expected_bytes(run, config.download.prefer)),
                run.run_accession.clone(),
            )
        });
    }
}

/// The size of the files that this run needs, as far as the archive lists it.
fn expected_bytes(run: &RunRecord, preference: DownloadPreference) -> u64 {
    select_remote_files(run, preference)
        .iter()
        .filter_map(|file| file.bytes)
        .sum()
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

struct Attempt<'a> {
    db: &'a Database,
    paths: &'a ProjectPaths,
    config: &'a ProjectConfig,
    run: &'a RunRecord,
    remotes: Vec<&'a RemoteFile>,
    request: DownloadRequest<'a>,
    digest: String,
    observation: DownloadObservation,
}

impl<'a> Attempt<'a> {
    fn capture(
        db: &'a Database,
        paths: &'a ProjectPaths,
        config: &'a ProjectConfig,
        run: &'a RunRecord,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let preference = config.download.prefer;
        // Preserve the catalog's transfer order for resumable multifile downloads.
        let remotes = select_remote_files(run, preference);
        let request = DownloadOptions::request(run.library_layout, preference, remotes.clone());
        let digest = request.digest()?;
        db.set_job_request(&digest)?;
        Ok(Self {
            db,
            paths,
            config,
            run,
            remotes,
            request,
            digest,
            observation: observe_download(db, fence)?,
        })
    }

    fn download_files(
        &self,
        transfer: &Path,
        admission: &ExecutionResources,
        connections: &Arc<Connections>,
        fence: &Fence<'_>,
    ) -> Result<Vec<CachedFile>> {
        let remotes = &self.remotes;
        if remotes.is_empty() {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "no downloadable files resolved for {}",
                self.run.run_accession
            )));
        }
        let mut names = std::collections::BTreeSet::new();
        for remote in remotes {
            if matches!(remote.basename.as_str(), "" | "." | "..")
                || !names.insert(sanitize_basename(&remote.basename))
            {
                return Err(Condition::InvalidInput
                    .with_message("download basenames are empty or collide after sanitizing"));
            }
            if let Some(md5) = &remote.md5
                && (md5.len() != 32 || !md5.bytes().all(|byte| byte.is_ascii_hexdigit()))
            {
                return Err(Condition::InvalidInput.with_message("invalid authoritative MD5"));
            }
        }
        let layout = self.run.library_layout;
        if remotes.iter().any(|file| file.kind.is_fastq()) && !complete_fastq_group(layout, remotes)
        {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "download selection is not a complete FASTQ group for {layout} layout{}",
                joined_hint(self.run)
            )));
        }
        let raw = transfer.join("raw");
        remotes
            .iter()
            .map(|remote| {
                fence.poll()?;
                // Each file has its own directory so checkpoint names cannot collide.
                let basename = sanitize_basename(&remote.basename);
                let target = raw.join(&basename).join(basename);
                verify_existing_or_download(
                    remote,
                    &target,
                    &target.with_added_extension("part"),
                    &self.paths.generations_dir,
                    (&self.config.download, connections),
                    admission,
                    fence,
                )
            })
            .collect()
    }

    fn verify_request(&self, db: &Database) -> Result<()> {
        let latest = db
            .get_run_for_ingest(&self.run.run_accession)?
            .ok_or_else(|| Condition::InputChanged.with_message("download run disappeared"))?;
        if !same_source_request(self.run, &latest, self.config.download.prefer) {
            return Err(Condition::InputChanged
                .with_message("download source metadata changed during transfer"));
        }
        Ok(())
    }

    fn verify_current(&self, db: &Database, fence: &Fence<'_>) -> Result<()> {
        self.observation.verify_current(db, fence)?;
        self.verify_request(db)
    }

    fn verify_catalog(&self, db: &Database) -> Result<()> {
        self.observation.verify_catalog(db)?;
        self.verify_request(db)
    }

    /// Keep what the reads showed about a layout that came from the number of files.
    fn record_reads(&self, db: &Database, change: Option<&LayoutChange>) -> Result<()> {
        if change.is_none() || change == self.run.layout_change() {
            return Ok(());
        }
        let mut files = self.run.remote_files.clone();
        for file in &mut files {
            file.layout_change = change.cloned();
        }
        db.set_remote_files(&self.run.run_accession, &files)
    }

    fn complete(&self, db: &Database, bytes: u64, reused: bool) -> Result<()> {
        let files = &self.request.parameters.files;
        let state = match files.as_slice() {
            [file] if artifact_kind(file) == ArtifactKind::Sra => RunState::ExtractPending,
            _ => RunState::Verified,
        };
        let run = &self.run.run_accession;
        db.set_run_state(run, state, None)?;
        db.append_event(
            "download",
            Some(run),
            "download verified",
            json!({"files":files.len(),"bytes":bytes,"reused":reused}),
        )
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
