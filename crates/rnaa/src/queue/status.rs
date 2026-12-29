//! Where a queue stands, and putting failed runs back.
use super::effort::unused;
use super::files::{Life, Limits, Outcome, Queue, Record, State, Worker};
use anyhow::{Result, bail};
use rnaa_runtime::usage::gigabytes;
use serde::Serialize;
use std::{
    collections::{BTreeMap, HashSet},
    path::Path,
    time::Duration,
};

/// Failed runs that the text output names.
const NAMED: usize = 20;

#[derive(Serialize)]
struct Report {
    schema_version: u32,
    runs: usize,
    waiting: usize,
    running: usize,
    /// Failures that are tried again without your help.
    to_repeat: usize,
    done: usize,
    failed: usize,
    failed_by_class: BTreeMap<&'static str, usize>,
    download_bytes_done: u64,
    download_bytes_left: u64,
    stopped: bool,
    /// From the results of the last day; absent without any.
    #[serde(skip_serializing_if = "Option::is_none")]
    hours_left: Option<f64>,
    /// Attempts that ended, by outcome.
    attempts: BTreeMap<&'static str, u64>,
    /// Part of the CPU time of ended counting commands that no step used, and in hours.
    #[serde(skip_serializing_if = "Option::is_none")]
    unused_cpu_share: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    unused_cpu_hours: Option<f64>,
    workers: Vec<Worker>,
    ended_workers: Vec<Worker>,
    failures: Vec<Record>,
}

fn read(queue: &Queue, most: u32) -> Result<Report> {
    let now = queue.now()?;
    let workers = queue.workers(now)?;
    let living: BTreeMap<_, _> = workers
        .iter()
        .map(|(worker, life)| (worker.id.clone(), *life))
        .collect();
    let snapshot = queue.snapshot()?;
    let units = queue.units()?;
    let (ended, active): (Vec<_>, Vec<_>) = workers
        .into_iter()
        .partition(|(_, life)| *life == Life::Gone);
    let [ended_workers, workers] =
        [ended, active].map(|workers| workers.into_iter().map(|(worker, _)| worker).collect());
    let mut report = Report {
        schema_version: 1,
        runs: units.len(),
        waiting: 0,
        running: 0,
        to_repeat: 0,
        done: 0,
        failed: 0,
        failed_by_class: BTreeMap::new(),
        download_bytes_done: 0,
        download_bytes_left: 0,
        stopped: queue.stop_file().exists(),
        hours_left: None,
        attempts: snapshot.outcomes.clone(),
        unused_cpu_share: None,
        unused_cpu_hours: None,
        workers,
        ended_workers,
        failures: Vec::new(),
    };
    let mut recent = Vec::new();
    for unit in &units {
        let attempts = snapshot.of(&unit.run);
        let state = queue.state(&unit.run, &attempts, &living, most);
        let mut left = unit.bytes;
        match state {
            State::Waiting | State::Abandoned => report.waiting += 1,
            State::Running | State::Uncertain => report.running += 1,
            State::Done => {
                report.done += 1;
                report.download_bytes_done += std::mem::take(&mut left);
                if let Some(record) = queue.finished(&unit.run, &attempts) {
                    recent.push((record, unit.bytes));
                }
            }
            State::Failed(_) => report.to_repeat += 1,
            State::Given(outcome) => {
                report.failed += 1;
                left = 0;
                *report.failed_by_class.entry(outcome.as_str()).or_default() += 1;
                report.failures.extend(queue.record(&unit.run, &attempts));
            }
        }
        report.download_bytes_left += left;
    }
    let both = report.workers.iter().chain(&report.ended_workers);
    if let Some((share, hours)) = unused(both.filter_map(|worker| worker.utilisation.as_ref())) {
        (report.unused_cpu_share, report.unused_cpu_hours) = (Some(share), Some(hours));
    }
    report.hours_left = hours_left(&recent, now, report.download_bytes_left);
    Ok(report)
}

/// From the bytes that all workers together finished in the last day.
fn hours_left(
    finished: &[(std::time::SystemTime, u64)],
    now: std::time::SystemTime,
    left: u64,
) -> Option<f64> {
    const DAY: Duration = Duration::from_secs(24 * 3600);
    let ages: Vec<_> = finished
        .iter()
        .map(|(at, bytes)| (now.duration_since(*at).unwrap_or_default(), *bytes))
        .filter(|(age, _)| *age < DAY)
        .collect();
    let bytes: u64 = ages.iter().map(|(_, bytes)| bytes).sum();
    let span = ages.iter().map(|(age, _)| *age).max()?.as_secs_f64();
    // The first result has no beginning, so a few are needed.
    (ages.len() >= 5 && span > 60.0 && bytes > 0)
        .then_some(left as f64 * span / bytes as f64 / 3600.0)
}

pub(super) fn run(directory: &Path, json: bool) -> Result<()> {
    let (queue, description) = Queue::open(directory)?;
    let report = read(&queue, description.max_attempts)?;
    if json {
        return crate::print_json(&report);
    }
    println!("runs\t{}", report.runs);
    println!("done\t{}", report.done);
    println!("running\t{}", report.running);
    println!("waiting\t{}", report.waiting);
    println!("to_repeat\t{}", report.to_repeat);
    println!("failed\t{}", report.failed);
    println!(
        "downloads\t{} of {} finished{}",
        gigabytes(report.download_bytes_done),
        gigabytes(report.download_bytes_done + report.download_bytes_left),
        report.hours_left.map_or_else(String::new, |hours| format!(
            "; about {hours:.1} h left at this speed"
        ))
    );
    let sum = |value: fn(&Limits) -> u64| -> u64 {
        report
            .workers
            .iter()
            .map(|worker| value(&worker.limits))
            .sum()
    };
    println!(
        "workers\t{} with {} threads",
        report.workers.len(),
        sum(|limits| limits.cpu_threads)
    );
    if !report.attempts.is_empty() {
        let list: Vec<_> = report
            .attempts
            .iter()
            .map(|(outcome, attempts)| format!("{attempts} {outcome}"))
            .collect();
        println!("attempts\t{}", list.join(", "));
    }
    if let (Some(share), Some(hours)) = (report.unused_cpu_share, report.unused_cpu_hours) {
        println!("unused_cpu\t{:.0}% ({hours:.1} h)", 100.0 * share);
    }
    let stopped = report.ended_workers.iter().rev();
    for (worker, problem) in stopped
        .filter_map(|worker| Some((worker, worker.problem.as_deref()?)))
        .take(NAMED)
    {
        println!("worker_stopped\t{}\t{}\t{problem}", worker.id, worker.node);
    }
    for record in report.failures.iter().take(NAMED) {
        println!(
            "failed\t{}\t{}\t{}\t{}",
            record.run,
            record.outcome.as_str(),
            record.stage.as_deref().unwrap_or("-"),
            record.reason.as_deref().unwrap_or("-")
        );
    }
    if report.failures.len() > NAMED {
        println!(
            "failed\t... and {} more; see --json",
            report.failures.len() - NAMED
        );
    }
    if report.stopped {
        eprintln!(
            "note: the queue is stopped, so workers take no more runs; `rnaa queue retry` lets it go on"
        );
    } else if report.workers.is_empty() && report.waiting + report.to_repeat > 0 {
        eprintln!(
            "note: no worker is active; start some with `rnaa queue work {}`",
            directory.display()
        );
    }
    if report
        .failed_by_class
        .contains_key(Outcome::NeedsResources.as_str())
    {
        eprintln!(
            "note: runs that lacked memory or disk are taken by a worker that has 1.5 times as much"
        );
    }
    Ok(())
}

/// Put back runs that are not tried again by themselves: those that are named, or
/// all but those with unusable data.
pub(super) fn retry(directory: &Path, runs: &[String]) -> Result<()> {
    let (queue, description) = Queue::open(directory)?;
    let now = queue.now()?;
    let living = queue
        .workers(now)?
        .into_iter()
        .map(|(worker, life)| (worker.id, life))
        .collect();
    let snapshot = queue.snapshot()?;
    let units = queue.units()?;
    let known: HashSet<_> = units.iter().map(|unit| unit.run.as_str()).collect();
    if let Some(run) = runs.iter().find(|run| !known.contains(run.as_str())) {
        bail!("{run} is not in this queue");
    }
    let mut back = 0;
    for unit in &units {
        let attempts = snapshot.of(&unit.run);
        let state = queue.state(&unit.run, &attempts, &living, description.max_attempts);
        let State::Given(outcome) = state else {
            continue;
        };
        let chosen = if runs.is_empty() {
            outcome != Outcome::PermanentData
        } else {
            runs.contains(&unit.run)
        };
        if chosen {
            queue.put_back(&unit.run, &attempts)?;
            back += 1;
        }
    }
    let stopped = queue.stop_file().exists();
    if stopped {
        std::fs::remove_file(queue.stop_file())?;
    }
    println!("put_back\t{back}");
    Ok(())
}
