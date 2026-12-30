//! Progress, throughput and ETA projections from durable project records.
mod activity;
use activity::{WorkCounts, is_project_stage_done};
mod history;
mod steps;
use crate::quality;
use crate::resources::SchedulerBudget;
use crate::run_state::{is_download_complete_state, is_ingest_failure, is_preprocess_done_state};
use anyhow::Result;
use history::{EventHistory, EventWindow, elapsed_seconds, finished_since};
use rnaa_ingest::download::LiveSpeed;
use rnaa_storage::Database;
use rnaa_storage::config::{DownloadPreference, ProjectConfig};
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::model::{
    ArtifactKind, ArtifactRecord, EventRecord, ProjectStageRecord, RunRecord,
};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::{ProjectStageState, RunState};
use std::{
    collections::{BTreeMap, BTreeSet},
    time::Duration,
};
pub(crate) use steps::Steps;

/// Estimates from less time than this jump about.
const MEANINGFUL_SECONDS: f64 = 60.0;
/// Every view reads the same number of events and so tells the same.
const RECENT_EVENTS: usize = 10_000;

/// Lines that differ at each refresh while nothing else happens.
const CLOCKS: [&str; 3] = ["Elapsed", "ETA", "Speed"];

/// Writes the status block of a running command.
pub(crate) struct ProgressPrinter {
    /// A person watches, so clocks are worth refreshing.
    interactive: bool,
    last: Vec<String>,
}

impl ProgressPrinter {
    pub(crate) fn new() -> Self {
        Self {
            interactive: std::io::IsTerminal::is_terminal(&std::io::stdout()),
            last: Vec::new(),
        }
    }

    /// What to write for this block. A log gets the block once, and later the
    /// lines that changed with the time, but nothing when only clocks moved.
    fn update(&mut self, lines: Vec<String>) -> Option<String> {
        let clock = |line: &String| CLOCKS.contains(&line.split('\t').next().unwrap_or_default());
        let news = |line: &&String| !clock(line) && !self.last.contains(line);
        let text = if self.interactive || self.last.is_empty() {
            (self.last != lines).then(|| lines.join("\n"))
        } else if lines.iter().any(|line| news(&line)) {
            let changed = lines.iter().filter(|line| clock(line) || news(line));
            Some(changed.cloned().collect::<Vec<_>>().join("\n"))
        } else {
            None
        };
        if text.is_some() {
            self.last = lines;
        }
        text
    }
}

pub(crate) fn print_run_progress(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    scheduler: &SchedulerBudget,
    elapsed: Duration,
    printer: &mut ProgressPrinter,
) -> Result<()> {
    let runs = db.list_active_runs_for_progress()?;
    let stages = db.list_project_stage_states()?;
    let progress = load_progress_snapshot(db, &runs, &stages, config)?;
    let decisions = db.eligibilities_for(runs.iter().map(|run| run.run_accession.as_str()))?;
    let skipped_qc = quality::count_excluded(&runs, config, &decisions);
    rnaa_storage::activity::set(&progress.active_detail, None);
    let mut lines = vec![
        format!("Project\t{}", paths.root.display()),
        format!("Elapsed\t{}", format_duration(elapsed)),
        format!(
            "Stage\t{} | download {}/{} | preprocess {} | quant {}/{}",
            progress.active_stage,
            progress.download_done,
            progress.total_runs,
            progress.preprocess_display(),
            progress.quant_done,
            progress.total_runs,
        ),
    ];
    lines.extend(progress.eta_line());
    lines.extend([
        format!("Active\t{}", progress.active_detail),
        format!(
            "Workers\tbudget {} | download {} | preprocess up_to {}x{} | quant up_to {}x{} | deseq2 {} | corr {}{}",
            scheduler.cpu_budget,
            scheduler.download_workers,
            scheduler.preprocess_workers(false),
            scheduler.preprocess_threads,
            scheduler.quant_workers,
            scheduler.quant_threads,
            scheduler.deseq2_threads,
            scheduler.corr_threads,
            if scheduler.requested_worker_budget > 0 {
                String::new()
            } else {
                format!(" | reserve {}", scheduler.reserve_workers)
            }
        ),
    ]);
    if skipped_qc > 0 {
        lines.push(format!("Skipped\t{skipped_qc} run(s) excluded by QC gate"));
    }
    if let Some(speed) = progress.download_speed() {
        lines.push(format!("Speed\t{speed} download"));
    }
    lines.push(format!(
        "Paths\t{} | {}",
        paths.samplesheet_path().display(),
        paths.logs_dir.display()
    ));
    if let Some(text) = printer.update(lines) {
        println!("{text}");
    }
    Ok(())
}

pub(crate) struct ProgressSnapshot {
    pub(crate) total_runs: u64,
    pub(crate) download_done: u64,
    pub(crate) preprocess_enabled: bool,
    pub(crate) preprocess_done: u64,
    pub(crate) quant_done: u64,
    pub(crate) normalize_done: bool,
    pub(crate) corr_stage_done: bool,
    pub(crate) downloaded_bytes: u64,
    pub(crate) expected_total_bytes: u64,
    pub(crate) download_rate_bps: f64,
    pub(crate) quant_rate_runs_per_sec: f64,
    pub(crate) download_eta: Option<Duration>,
    pub(crate) processing_eta: Option<Duration>,
    pub(crate) total_eta: Option<Duration>,
    pub(crate) limiting_stage: &'static str,
    pub(crate) active_stage: &'static str,
    pub(crate) active_detail: String,
}

pub(crate) fn load_progress_snapshot(
    db: &Database,
    runs: &[RunRecord],
    stages: &[ProjectStageRecord],
    config: &ProjectConfig,
) -> Result<ProgressSnapshot> {
    let artifacts = db.run_artifacts_by_kind(
        runs.iter().map(|run| run.run_accession.as_str()),
        OutputGroup::Download.shared_payload_kinds(),
    )?;
    let events = db.list_events(RECENT_EVENTS)?;
    let live = LiveSpeed::read(&ProjectPaths::new(db.project()?.root_dir));
    Ok(compute_progress_snapshot(
        runs,
        &artifacts,
        &events,
        stages,
        config,
        live.as_ref(),
    ))
}

fn compute_progress_snapshot(
    runs: &[RunRecord],
    artifacts: &[ArtifactRecord],
    events: &[EventRecord],
    project_stages: &[ProjectStageRecord],
    config: &ProjectConfig,
    live: Option<&LiveSpeed>,
) -> ProgressSnapshot {
    let sizes = run_sizes(runs, config.download.prefer);
    let history = EventHistory::observe(runs, events, &sizes);
    let total_runs = runs.len() as u64;
    let count = |state: RunState| runs.iter().filter(|run| run.state == state).count() as u64;
    let extraction_pending = runs.iter().any(|run| {
        matches!(
            run.state,
            RunState::ExtractPending | RunState::ExtractRunning | RunState::ExtractFailed
        )
    });
    let preprocess_enabled = config.quant.preprocess;
    let work = WorkCounts {
        total_runs,
        left_to_preprocess: size_of(runs, &sizes, |run| !is_preprocess_done_state(run.state)),
        left_to_quantify: size_of(runs, &sizes, |run| run.state != RunState::QuantDone),
        download_active: count(RunState::Downloading),
        preprocess_enabled,
        preprocess_running: count(RunState::PreprocessRunning),
        preprocess_done: if preprocess_enabled {
            runs.iter()
                .filter(|run| is_preprocess_done_state(run.state))
                .count() as u64
        } else {
            total_runs
        },
        quant_running: count(RunState::QuantRunning),
        quant_done: runs
            .iter()
            .filter(|run| run.state == RunState::QuantDone)
            .count() as u64,
    };
    let normalize_done =
        total_runs > 0 && is_project_stage_done(project_stages, &["deseq2", "normalize"]);
    let corr_stage_done = total_runs > 0 && is_project_stage_done(project_stages, &["corr"]);
    let downloads = DownloadProgress::observe(runs, artifacts, config);
    // A running command measures the speed. Otherwise earlier downloads tell it.
    let (download_rate_bps, arriving_bytes) = match live {
        Some(live) if live.speed.seconds >= MEANINGFUL_SECONDS => (
            live.speed.bytes_per_second,
            live.speed
                .received_bytes
                .saturating_sub(finished_since(events, live.started_at())),
        ),
        Some(_) => (0.0, 0),
        None => (history.download_bps, 0),
    };
    let quant_rate_runs_per_sec = history.quant.rate();
    // Archives that were removed after counting are not left to download.
    let download_eta = if downloads.download_done >= total_runs {
        Some(Duration::ZERO)
    } else {
        duration_from_rate(
            downloads
                .expected_total_bytes
                .saturating_sub(downloads.downloaded_bytes)
                .saturating_sub(arriving_bytes) as f64,
            download_rate_bps,
        )
    };
    let processing_eta = if extraction_pending {
        None
    } else {
        processing_eta(&history, &work, normalize_done, corr_stage_done)
    };
    let (total_eta, limiting_stage) = if extraction_pending {
        (None, "extraction")
    } else {
        total_eta(download_eta, processing_eta)
    };
    let (active_stage, active_detail) =
        work.activity(runs, project_stages, normalize_done, corr_stage_done);
    ProgressSnapshot {
        total_runs,
        download_done: downloads.download_done,
        preprocess_enabled,
        preprocess_done: work.preprocess_done,
        quant_done: work.quant_done,
        normalize_done,
        corr_stage_done,
        downloaded_bytes: downloads.downloaded_bytes,
        expected_total_bytes: downloads.expected_total_bytes,
        download_rate_bps,
        quant_rate_runs_per_sec,
        download_eta,
        processing_eta,
        total_eta,
        limiting_stage,
        active_stage,
        active_detail,
    }
}

/// Downloaded runs and bytes against the expected total.
struct DownloadProgress {
    download_done: u64,
    downloaded_bytes: u64,
    expected_total_bytes: u64,
}

impl DownloadProgress {
    fn observe(runs: &[RunRecord], artifacts: &[ArtifactRecord], config: &ProjectConfig) -> Self {
        let sra_sources = runs
            .iter()
            .filter(|run| rnaa_ingest::download::sra_selected(run, config.download.prefer))
            .map(|run| run.run_accession.as_str())
            .collect::<BTreeSet<_>>();
        // Extracted reads are processing outputs, not additional network transfers.
        let downloaded = |artifact: &&ArtifactRecord| {
            artifact.kind == ArtifactKind::Sra
                || artifact.kind.is_raw_fastq()
                    && !artifact
                        .run_accession
                        .as_deref()
                        .is_some_and(|run| sra_sources.contains(run))
        };
        let mut downloaded_runs = runs
            .iter()
            .filter(|run| is_download_complete_state(run.state))
            .map(|run| run.run_accession.as_str())
            .collect::<BTreeSet<_>>();
        let downloaded_bytes = artifacts
            .iter()
            .filter(downloaded)
            .map(|artifact| {
                downloaded_runs.extend(artifact.run_accession.as_deref());
                artifact.bytes
            })
            .sum::<u64>();
        Self {
            download_done: downloaded_runs.len() as u64,
            downloaded_bytes,
            expected_total_bytes: estimate_total_download_bytes(runs, config.download.prefer)
                .max(downloaded_bytes),
        }
    }
}

/// Remaining preprocessing, quantification, DE and correlation time, summing
/// whichever parts can be estimated.
fn processing_eta(
    history: &EventHistory,
    work: &WorkCounts,
    normalize_done: bool,
    corr_stage_done: bool,
) -> Option<Duration> {
    let preprocess_eta = if work.preprocess_enabled {
        duration_from_rate(
            work.left_to_preprocess,
            history.preprocess.bytes_per_second(),
        )
    } else {
        Some(Duration::from_secs(0))
    };
    let quant_eta = duration_from_rate(work.left_to_quantify, history.quant.bytes_per_second());
    let stage_eta = |done: bool, window: &EventWindow| {
        if done {
            Some(Duration::from_secs(0))
        } else {
            elapsed_seconds(window.last_started?, window.last_completed?)
                .map(Duration::from_secs_f64)
        }
    };
    let de_eta = stage_eta(normalize_done, &history.de);
    let corr_eta = stage_eta(corr_stage_done, &history.corr);
    // Without a measured speed the time for the remaining runs is unknown.
    let reads = preprocess_eta.unwrap_or_default() + quant_eta?;
    // Add the downstream forecast when both cohort stages can be estimated.
    Some(match de_eta.zip(corr_eta) {
        Some((de, corr)) => reads + de + corr,
        None => reads,
    })
}

/// The overall estimate and which part limits it.
fn total_eta(
    download_eta: Option<Duration>,
    processing_eta: Option<Duration>,
) -> (Option<Duration>, &'static str) {
    match (download_eta, processing_eta) {
        (Some(d), Some(p)) if d.is_zero() && p.is_zero() => (Some(d), "none"),
        (Some(d), None) if d.is_zero() => (Some(d), "processing"),
        (Some(d), Some(p)) if d >= p => (Some(d), "download"),
        (Some(_), Some(p)) => (Some(p), "processing"),
        (Some(d), None) => (Some(d), "download"),
        (None, Some(p)) => (Some(p), "processing"),
        (None, None) => (None, "unknown"),
    }
}

pub(crate) fn ratio_pct(done: u64, total: u64) -> f64 {
    if total == 0 {
        0.0
    } else {
        (done as f64) * 100.0 / (total as f64)
    }
}

/// The bytes to download for each run. They are a fair measure of the work with it.
/// Runs of unknown size count as much as the others do on average.
fn run_sizes(runs: &[RunRecord], prefer: DownloadPreference) -> BTreeMap<String, f64> {
    let size = |run| estimate_total_download_bytes(std::slice::from_ref(run), prefer) as f64;
    let mut sizes: BTreeMap<_, _> = runs
        .iter()
        .map(|run| (run.run_accession.clone(), size(run)))
        .collect();
    let known: Vec<f64> = sizes.values().copied().filter(|size| *size > 0.0).collect();
    let usual = if known.is_empty() {
        1.0
    } else {
        known.iter().sum::<f64>() / known.len() as f64
    };
    for size in sizes.values_mut().filter(|size| **size <= 0.0) {
        *size = usual;
    }
    sizes
}

fn size_of(
    runs: &[RunRecord],
    sizes: &BTreeMap<String, f64>,
    chosen: impl Fn(&RunRecord) -> bool,
) -> f64 {
    let chosen = runs.iter().filter(|run| chosen(run));
    chosen.map(|run| sizes[&run.run_accession]).sum()
}

pub(crate) fn estimate_total_download_bytes(runs: &[RunRecord], prefer: DownloadPreference) -> u64 {
    runs.iter()
        .flat_map(|run| rnaa_ingest::download::select_remote_files(run, prefer))
        .filter_map(|file| file.bytes)
        .fold(0, u64::saturating_add)
}

fn duration_from_rate(work_left: f64, rate_per_sec: f64) -> Option<std::time::Duration> {
    if work_left <= 0.0 {
        return Some(std::time::Duration::from_secs(0));
    }
    if rate_per_sec <= 0.0 {
        return None;
    }
    Some(std::time::Duration::from_secs_f64(work_left / rate_per_sec))
}

fn format_duration(duration: std::time::Duration) -> String {
    let secs = duration.as_secs();
    let hours = secs / 3600;
    let minutes = (secs % 3600) / 60;
    let seconds = secs % 60;
    format!("{hours:02}:{minutes:02}:{seconds:02}")
}

impl ProgressSnapshot {
    /// The same text wherever a speed is shown.
    pub(crate) fn download_speed(&self) -> Option<String> {
        (self.download_rate_bps > 0.0)
            .then(|| rnaa_runtime::usage::speed(self.download_rate_bps / 1e6))
    }

    pub(crate) fn eta_display(&self) -> [String; 3] {
        let complete = self.active_stage == "complete";
        [
            (self.download_eta, self.download_done >= self.total_runs),
            (self.processing_eta, complete),
            (self.total_eta, complete),
        ]
        .map(|(eta, done)| match eta {
            Some(duration) if done || !duration.is_zero() => format_duration(duration),
            _ if done => "00:00:00".into(),
            _ => "estimating".into(),
        })
    }

    /// The estimates that exist and are not over yet.
    pub(crate) fn eta_line(&self) -> Option<String> {
        let parts = [
            ("total", self.total_eta),
            ("download", self.download_eta),
            ("processing", self.processing_eta),
        ]
        .into_iter()
        .filter_map(|(name, eta)| {
            let eta = eta.filter(|eta| !eta.is_zero())?;
            Some(format!("{} {name}", format_duration(eta)))
        })
        .collect::<Vec<_>>();
        (!parts.is_empty()).then(|| format!("ETA\t{}", parts.join(" | ")))
    }

    pub(crate) fn preprocess_display(&self) -> String {
        if self.preprocess_enabled {
            format!("{}/{}", self.preprocess_done, self.total_runs)
        } else {
            "off".to_string()
        }
    }
}

#[cfg(test)]
mod tests;
