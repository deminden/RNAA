//! Where a queue stands, and putting failed runs back.
use super::effort::{unused, waited_for};
use super::files::{Life, Limits, Outcome, Queue, Record, State, Worker};
use super::{draws, live};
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
    /// Part of the processor time that active workers did not use in the last hour, as the
    /// system measures it.
    #[serde(skip_serializing_if = "Option::is_none")]
    unused_cpu_last_hour_share: Option<f64>,
    /// Hours in which a worker received nothing, by the reason.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    network_waited_hours: BTreeMap<String, f64>,
    /// Bootstrap samples, if the queue wants some.
    #[serde(skip_serializing_if = "Option::is_none")]
    draws: Option<draws::Report>,
    /// By the group of the runs, if `queue prioritize` named groups.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    groups: BTreeMap<String, Group>,
    /// Active workers by what they wait for now, while no file arrives for them.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    waiting_workers: BTreeMap<String, usize>,
    /// Workers that receive their files much slower than the others.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    slow_workers: Vec<live::Slow>,
    /// Workers that count without using processor time.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    stalled_workers: Vec<live::Stalled>,
    workers: Vec<Worker>,
    ended_workers: Vec<Worker>,
    failures: Vec<Record>,
    /// Runs that lacked memory or disk, and no active worker has enough more.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    needs_larger_worker: Vec<String>,
}

#[derive(Default, Serialize)]
struct Group {
    /// The highest of its runs.
    priority: Option<i64>,
    runs: usize,
    done: usize,
    running: usize,
    waiting: usize,
    to_repeat: usize,
    failed: usize,
}

impl Group {
    fn add(&mut self, priority: i64, state: &State) {
        self.priority = self.priority.max(Some(priority));
        self.runs += 1;
        *match state {
            State::Waiting | State::Abandoned => &mut self.waiting,
            State::Running | State::Uncertain => &mut self.running,
            State::Done => &mut self.done,
            State::Failed(_) => &mut self.to_repeat,
            State::Given(_) => &mut self.failed,
        } += 1;
    }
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
    let workers: Vec<Worker> = workers;
    let (waiting_workers, slow_workers) = live::look(&workers);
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
        unused_cpu_last_hour_share: live::unused(&workers).map(|(share, _)| share),
        network_waited_hours: BTreeMap::new(),
        draws: None,
        groups: BTreeMap::new(),
        waiting_workers,
        slow_workers,
        stalled_workers: live::Stalled::find(&workers),
        workers,
        ended_workers,
        failures: Vec::new(),
        needs_larger_worker: Vec::new(),
    };
    let mut recent = Vec::new();
    let mut done = Vec::new();
    let grouped = units.iter().any(|unit| !unit.place.group.is_empty());
    for unit in &units {
        let attempts = snapshot.of(&unit.run);
        let state = queue.state(&unit.run, &attempts, &living, most);
        if grouped {
            let group = report.groups.entry(unit.place.group.clone()).or_default();
            group.add(unit.place.priority, &state);
        }
        let mut left = unit.bytes;
        match state {
            State::Waiting | State::Abandoned => report.waiting += 1,
            State::Running | State::Uncertain => report.running += 1,
            State::Done => {
                report.done += 1;
                done.push(unit.run.as_str());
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
                let record = queue.record(&unit.run, &attempts);
                if let (Outcome::NeedsResources, Some(record)) = (outcome, &record)
                    && !report
                        .workers
                        .iter()
                        .filter(|worker| !worker.only_draws)
                        .any(|worker| record.suits(worker.limits, &attempts, most))
                {
                    report.needs_larger_worker.push(unit.run.clone());
                }
                report.failures.extend(record);
            }
        }
        report.download_bytes_left += left;
    }
    report.draws = draws::Report::of(queue, done.into_iter())?;
    let both = report.workers.iter().chain(&report.ended_workers);
    let used = both.filter_map(|worker| worker.utilisation.as_ref());
    report.network_waited_hours = waited_for(used.clone());
    if let Some((share, hours)) = unused(used) {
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
    for outcome in [Outcome::ExcludedByQuality, Outcome::Stalled] {
        let outcome = outcome.as_str();
        if let Some(runs) = report.failed_by_class.get(outcome) {
            println!("{outcome}\t{runs} of the failed ones");
        }
    }
    println!(
        "downloads\t{} of {} finished{}",
        gigabytes(report.download_bytes_done),
        gigabytes(report.download_bytes_done + report.download_bytes_left),
        report.hours_left.map_or_else(String::new, |hours| format!(
            "; about {hours:.1} h left at this speed"
        ))
    );
    if let Some(draws) = &report.draws {
        draws.print(NAMED);
    }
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
    if !report.waiting_workers.is_empty() {
        let mut list: Vec<_> = report.waiting_workers.iter().collect();
        list.sort_by_key(|(_, workers)| std::cmp::Reverse(**workers));
        let list: Vec<_> = list
            .into_iter()
            .map(|(reason, workers)| format!("{workers} for {reason}"))
            .collect();
        println!("workers_wait\t{}", list.join(", "));
    }
    if !report.attempts.is_empty() {
        let list: Vec<_> = report
            .attempts
            .iter()
            .map(|(outcome, attempts)| format!("{attempts} {outcome}"))
            .collect();
        println!("attempts\t{}", list.join(", "));
    }
    if let (Some(share), Some(hours)) = (report.unused_cpu_share, report.unused_cpu_hours) {
        println!(
            "unused_cpu\t{:.0}% ({hours:.1} h) of all ended commands since the start",
            100.0 * share
        );
    }
    if let Some((share, workers)) = live::unused(&report.workers) {
        println!(
            "unused_cpu_last_hour\t{:.0}% of {workers} active workers",
            100.0 * share
        );
    }
    if !report.network_waited_hours.is_empty() {
        let mut list: Vec<_> = report.network_waited_hours.iter().collect();
        list.sort_by(|left, right| right.1.total_cmp(left.1));
        let list: Vec<_> = list
            .into_iter()
            .map(|(reason, hours)| format!("{reason} {hours:.1} h"))
            .collect();
        println!("network_waited_for\t{}", list.join(", "));
    }
    let mut groups: Vec<_> = report.groups.iter().collect();
    groups.sort_by_key(|(_, group)| std::cmp::Reverse(group.priority));
    if !groups.is_empty() {
        println!("group\tpriority\truns\tdone\trunning\twaiting\tto_repeat\tfailed");
    }
    for (name, group) in groups {
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            if name.is_empty() { "-" } else { name },
            group.priority.unwrap_or_default(),
            group.runs,
            group.done,
            group.running,
            group.waiting,
            group.to_repeat,
            group.failed
        );
    }
    live::print(&report.workers);
    let stopped = report.ended_workers.iter().rev();
    for (worker, problem) in stopped
        .filter_map(|worker| Some((worker, worker.problem.as_deref()?)))
        .take(NAMED)
    {
        println!("worker_stopped\t{}\t{}\t{problem}", worker.id, worker.node);
    }
    let assumed: Vec<_> = report
        .workers
        .iter()
        .chain(&report.ended_workers)
        .flat_map(|worker| &worker.assumed_fragment_lengths)
        .map(String::as_str)
        .collect();
    if !assumed.is_empty() {
        println!(
            "fragment_length_assumed\t{}\t{}\tno pair shows it: {}",
            assumed.len(),
            rnaa_storage::util::some_of(&assumed),
            crate::ingest::fragments::CAUSES
        );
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
    } else if report.workers.iter().all(|worker| worker.only_draws)
        && report.waiting + report.to_repeat > 0
    {
        eprintln!(
            "note: no worker is active; start some with `rnaa queue work {}`",
            directory.display()
        );
    }
    for stalled in &report.stalled_workers {
        eprintln!("note: {stalled}");
    }
    for slow in &report.slow_workers {
        eprintln!("note: {slow}");
    }
    if !report.needs_larger_worker.is_empty() {
        let runs: Vec<_> = report
            .needs_larger_worker
            .iter()
            .map(String::as_str)
            .collect();
        println!(
            "needs_larger_worker\t{}\tno worker at work can take {}",
            runs.len(),
            rnaa_storage::util::some_of(&runs)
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
/// all but those with unusable data or reads that did not pass.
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
    let (mut back, mut excluded) = (0, 0);
    for unit in &units {
        let attempts = snapshot.of(&unit.run);
        let state = queue.state(&unit.run, &attempts, &living, description.max_attempts);
        let State::Given(outcome) = state else {
            continue;
        };
        let chosen = if runs.is_empty() {
            excluded += usize::from(outcome == Outcome::ExcludedByQuality);
            !matches!(outcome, Outcome::PermanentData | Outcome::ExcludedByQuality)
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
    if excluded > 0 {
        eprintln!(
            "note: {excluded} run(s) that trimming excluded stay as they are. After a change of [quant.qc_gate] in the rnaa.toml of the queue, name them here and start new workers"
        );
    }
    let draws = draws::retry(&queue, runs)?;
    if draws > 0 {
        println!("draws_put_back\t{draws}");
    }
    Ok(())
}
