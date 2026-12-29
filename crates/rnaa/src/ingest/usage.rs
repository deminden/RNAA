//! Report how long the processors and the network waited, for the command and per run.
use anyhow::Result;
use chrono::{DateTime, TimeDelta, Utc};
use rnaa_runtime::usage::{Usage, Window, gigabytes, speed};
use rnaa_storage::jobs::{JobAttempt, JobStage};
use rnaa_storage::process_memory::current_process_peak_rss as peak_memory;
use rnaa_storage::{Database, RunRecord};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashSet},
    sync::Mutex,
};

/// Commands shorter than this print no advice about lost time.
const WORTH_A_NOTE: f64 = 60.0;

/// Kept for `--metrics-json`.
static LAST: Mutex<Option<serde_json::Value>> = Mutex::new(None);

#[derive(Debug, Serialize)]
struct Record {
    #[serde(flatten)]
    usage: Usage,
    /// The most resident memory of this process so far, including the reference index.
    #[serde(skip_serializing_if = "Option::is_none")]
    peak_memory_bytes: Option<u64>,
    /// Seconds in which at least one run was in this step.
    steps: BTreeMap<&'static str, f64>,
    runs: BTreeMap<String, RunSeconds>,
}

/// Seconds of one run in this command. Trimming that takes place while an archive is
/// decoded counts as extraction.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub(crate) struct RunSeconds {
    downloading: f64,
    /// Between the steps, for a processor, memory or disk space.
    waiting: f64,
    extracting: f64,
    trimming: f64,
    mapping: f64,
}

pub(crate) fn take_record() -> Option<serde_json::Value> {
    LAST.lock().ok()?.take()
}

/// What `--metrics-json` reports as `utilisation`.
pub(crate) fn keep_record(record: Option<serde_json::Value>) {
    if let Ok(mut last) = LAST.lock() {
        *last = record;
    }
}

/// Seconds of the steps of one run since a time.
pub(crate) fn of_run(db: &Database, run: &str, since: &str) -> Option<RunSeconds> {
    let since = DateTime::parse_from_rfc3339(since).ok()?.to_utc();
    let mut attempts = db.list_job_attempts(usize::MAX).ok()?;
    attempts.retain(|job| job.run_accession.as_deref() == Some(run));
    run_seconds(&attempts, since).remove(run)
}

pub(super) struct Observation {
    window: Window,
    started: DateTime<Utc>,
}

impl Observation {
    pub(super) fn start() -> Self {
        Self {
            window: Window::open(),
            started: Utc::now(),
        }
    }

    pub(super) fn finish(self, db: &Database, budget_threads: usize) -> Result<Usage> {
        let usage = self.window.close(budget_threads);
        let attempts = db.list_job_attempts(usize::MAX)?;
        keep_record(Some(serde_json::to_value(Record {
            usage: usage.clone(),
            peak_memory_bytes: peak_memory(),
            steps: step_seconds(&attempts, self.started),
            runs: run_seconds(&attempts, self.started),
        })?));
        // An automatic number of connections has already been lowered.
        let fixed = db.catalog_config()?.download.connections > 0;
        if let Some(limit) = usage.network.limit.as_ref().filter(|_| fixed) {
            eprintln!(
                "note: the network or the servers set the speed of the downloads, not the number of connections: {} in total with {} connections and {} with {}",
                speed(limit.fewer_megabytes_per_second),
                limit.fewer_connections,
                speed(limit.more_megabytes_per_second),
                limit.more_connections,
            );
        }
        Ok(usage)
    }
}

/// One line after a command that did both.
pub(super) fn print_idle(usage: &Usage) {
    println!(
        "idle\tprocessors {:.0}% | network {:.0}% of {:.0} s; {:.1} of {} threads in use on average, {} while downloading{}",
        100.0 * usage.processors.idle_share,
        100.0 * usage.network.idle_share,
        usage.seconds,
        usage.processors.mean_threads,
        usage.processors.budget_threads,
        speed(usage.network.megabytes_per_second),
        peak_memory().map_or_else(String::new, |bytes| format!(
            ", {} of memory at most",
            gigabytes(bytes)
        )),
    );
}

/// What a job request must allow for the same work.
pub(super) fn print_peak_memory() {
    if let Some(bytes) = peak_memory() {
        println!("peak_memory\t{}", gigabytes(bytes));
    }
}

const BOTH: &str = "`rnaa run --until quant` takes the options of both commands and counts runs while others download";

/// After `download`: nothing was counted meanwhile.
pub(super) fn note_after_download(usage: &Usage, files: usize) {
    if files > 1 && usage.seconds >= WORTH_A_NOTE {
        eprintln!(
            "note: no run was counted during these {:.0} s. {BOTH}",
            usage.seconds
        );
    }
}

/// After `quant`: several runs were downloaded by an earlier command that ended.
pub(super) fn note_after_quant(
    db: &Database,
    usage: &Usage,
    runs: &[RunRecord],
    attempted: &HashSet<String>,
) -> Result<()> {
    if usage.seconds < WORTH_A_NOTE || attempted.len() < 2 {
        return Ok(());
    }
    let day = Utc::now() - TimeDelta::days(1);
    let recent: HashSet<_> = db
        .list_job_attempts(usize::MAX)?
        .into_iter()
        .filter(|job| job.stage == JobStage::Download && job.state == "SUCCEEDED")
        .filter(|job| span(job).is_some_and(|(_, end)| end > day))
        .filter_map(|job| job.run_accession)
        .collect();
    let together = runs
        .iter()
        .filter(|run| attempted.contains(&run.run_accession) && recent.contains(&run.run_accession))
        .count();
    if together > 1 {
        eprintln!(
            "note: {together} of these runs were downloaded before this command, and nothing was downloaded during its {:.0} s. {BOTH}",
            usage.seconds
        );
    }
    Ok(())
}

type Span = (DateTime<Utc>, DateTime<Utc>);

fn span(job: &JobAttempt) -> Option<Span> {
    let parse = |text: &str| Some(DateTime::parse_from_rfc3339(text).ok()?.to_utc());
    Some((parse(&job.started_at)?, parse(job.finished_at.as_deref()?)?))
}

/// Overlapping runs count once, so that the sum over runs shows how many overlapped.
fn step_seconds(attempts: &[JobAttempt], since: DateTime<Utc>) -> BTreeMap<&'static str, f64> {
    let mut spans: BTreeMap<_, Vec<Span>> = BTreeMap::new();
    for job in attempts {
        let name = match job.stage {
            JobStage::Download => "downloading",
            JobStage::Extract | JobStage::ExtractSource => "extracting",
            JobStage::Preprocess => "trimming",
            JobStage::Quant => "mapping",
            _ => continue,
        };
        if let Some(span) = span(job).filter(|(start, _)| *start >= since) {
            spans.entry(name).or_default().push(span);
        }
    }
    spans
        .into_iter()
        .map(|(name, mut spans)| {
            spans.sort();
            let (mut covered, mut end) = (0.0, DateTime::<Utc>::MIN_UTC);
            for (from, to) in spans {
                covered += (to - from.max(end)).as_seconds_f64().max(0.0);
                end = end.max(to);
            }
            (name, covered)
        })
        .collect()
}

fn run_seconds(attempts: &[JobAttempt], since: DateTime<Utc>) -> BTreeMap<String, RunSeconds> {
    let mut spans: BTreeMap<&str, Vec<(Span, JobStage)>> = BTreeMap::new();
    for job in attempts {
        if let (Some(run), Some((start, end))) = (&job.run_accession, span(job))
            && start >= since
            && step(&mut RunSeconds::default(), job.stage).is_some()
        {
            spans
                .entry(run)
                .or_default()
                .push(((start, end), job.stage));
        }
    }
    let seconds = |time: TimeDelta| time.as_seconds_f64().max(0.0);
    spans
        .into_iter()
        .map(|(run, mut spans)| {
            spans.sort_by_key(|&(span, _)| span);
            let mut total = RunSeconds::default();
            let mut free = spans[0].0.0;
            for ((start, end), stage) in spans {
                total.waiting += seconds(start - free);
                *step(&mut total, stage).expect("only counted stages") += seconds(end - start);
                free = free.max(end);
            }
            (run.to_owned(), total)
        })
        .collect()
}

fn step(run: &mut RunSeconds, stage: JobStage) -> Option<&mut f64> {
    match stage {
        JobStage::Download => Some(&mut run.downloading),
        JobStage::Extract | JobStage::ExtractSource => Some(&mut run.extracting),
        JobStage::Preprocess => Some(&mut run.trimming),
        JobStage::Quant => Some(&mut run.mapping),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaps_between_the_steps_of_a_run_are_waiting_time() {
        let job = |stage, start: u32, end: u32| JobAttempt {
            attempt_id: String::new(),
            resource: "run:RUN1".into(),
            stage,
            run_accession: Some("RUN1".into()),
            request_sha256: None,
            owner: String::new(),
            fencing_token: 1,
            state: "SUCCEEDED".into(),
            cancel_requested: false,
            started_at: format!("2026-12-27T10:00:{start:02}+00:00"),
            heartbeat_ms: 0,
            lease_expires_ms: 0,
            finished_at: Some(format!("2026-12-27T10:00:{end:02}+00:00")),
            last_error: None,
        };
        let attempts = [
            job(JobStage::Quant, 30, 50),
            job(JobStage::Extract, 15, 25),
            job(JobStage::Download, 0, 10),
            job(JobStage::Retention, 50, 55),
        ];
        let since = DateTime::parse_from_rfc3339("2026-12-27T09:59:59+00:00").unwrap();
        let overlapping = [
            job(JobStage::Quant, 10, 20),
            job(JobStage::Quant, 15, 25),
            job(JobStage::Quant, 40, 45),
        ];
        assert_eq!(step_seconds(&overlapping, since.to_utc())["mapping"], 20.0);
        let runs = run_seconds(&attempts, since.to_utc());
        assert_eq!(
            runs["RUN1"],
            RunSeconds {
                downloading: 10.0,
                waiting: 10.0,
                extracting: 10.0,
                trimming: 0.0,
                mapping: 20.0
            }
        );
        let later = since + TimeDelta::seconds(5);
        assert_eq!(
            run_seconds(&attempts, later.to_utc())["RUN1"].downloading,
            0.0
        );
    }
}
