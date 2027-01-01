//! The status of a queue as text.
use super::*;

pub(super) fn report(report: &Report, directory: &Path) {
    runs(report);
    workers(report);
    effort(report);
    groups(report);
    remarks(report);
    failures(report);
    notes(report, directory);
}

/// How many runs are where, and how long it will take.
fn runs(report: &Report) {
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
}

/// The workers at work and what they wait for.
fn workers(report: &Report) {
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
}

/// How attempts ended, and what was not used.
fn effort(report: &Report) {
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
}

/// One line for each group.
fn groups(report: &Report) {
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
}

/// Workers that stopped, and runs that were counted with an assumption.
fn remarks(report: &Report) {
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
}

/// The first failures.
fn failures(report: &Report) {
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
}

/// What can be done.
fn notes(report: &Report, directory: &Path) {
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
}
