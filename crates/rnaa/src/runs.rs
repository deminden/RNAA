//! The runs of the project by state: which one is a command waiting for?
use crate::cli::RunsArgs;
use anyhow::Result;
use chrono::{DateTime, Utc};
use rnaa_storage::{Database, ProjectPaths, RunRecord, RunState};
use std::time::Duration;

/// How long a run has been in its state.
fn time_in_state(run: &RunRecord) -> Option<Duration> {
    let since = DateTime::parse_from_rfc3339(&run.updated_at).ok()?;
    (Utc::now() - since.with_timezone(&Utc)).to_std().ok()
}

fn words(time: Option<Duration>) -> String {
    let Some(minutes) = time.map(|time| time.as_secs() / 60) else {
        return "unknown".into();
    };
    match minutes {
        0..60 => format!("{minutes} min"),
        60..1440 => format!("{} h {} min", minutes / 60, minutes % 60),
        _ => format!("{} d {} h", minutes / 1440, minutes / 60 % 24),
    }
}

/// Runs that are not counted, if they are few enough for a glance.
pub(crate) fn unfinished(runs: &[RunRecord]) -> impl Iterator<Item = String> + '_ {
    const FEW: usize = 5;
    let left = || runs.iter().filter(|run| run.state != RunState::QuantDone);
    let few = left().count() <= FEW;
    left().filter(move |_| few).map(|run| {
        let time = words(time_in_state(run));
        format!("{}\t{} for {time}", run.run_accession, run.state)
    })
}

pub(crate) fn cmd_runs(paths: &ProjectPaths, db: &Database, args: &RunsArgs) -> Result<()> {
    let all = db.list_active_runs_for_progress()?;
    let mut runs: Vec<_> = all
        .iter()
        .filter(|run| match args.states.as_slice() {
            [] => args.all || run.state != RunState::QuantDone,
            states => states.contains(&run.state),
        })
        .collect();
    // The one that has not moved for longest comes first.
    runs.sort_by(|a, b| (&a.updated_at, &a.run_accession).cmp(&(&b.updated_at, &b.run_accession)));
    let attempts = db.attempts_by_run()?;
    if args.json {
        let rows: Vec<_> = runs
            .iter()
            .map(|run| {
                let attempts = attempts.get(&run.run_accession);
                serde_json::json!({
                    "run_accession": run.run_accession,
                    "state": run.state.as_str(),
                    "since": run.updated_at,
                    "seconds_in_state": time_in_state(run).map(|time| time.as_secs()),
                    "last_step": attempts.map(|(stage, _)| stage),
                    "attempts": attempts.map_or(0, |(_, count)| *count),
                    "last_error": run.last_error,
                })
            })
            .collect();
        return crate::print_json(&rows);
    }
    println!("run\tstate\ttime_in_state\tlast_step\tattempts\tlast_error");
    for run in &runs {
        let (stage, count) = attempts
            .get(&run.run_accession)
            .map_or(("", 0), |(stage, count)| (stage.as_str(), *count));
        let error = run.last_error.as_deref().unwrap_or_default();
        println!(
            "{}\t{}\t{}\t{stage}\t{count}\t{}",
            run.run_accession,
            run.state,
            words(time_in_state(run)),
            error.replace(['\n', '\r', '\t'], " ")
        );
    }
    eprintln!("note: {} of {} runs", runs.len(), all.len());
    let busy = |run: &&RunRecord| {
        matches!(
            run.state,
            RunState::Downloading
                | RunState::ExtractRunning
                | RunState::PreprocessRunning
                | RunState::QuantRunning
        )
    };
    if runs.iter().any(busy) && rnaa_storage::activity::Activity::read(paths).is_none() {
        eprintln!(
            "note: no command has reported for a minute, so nobody works on them now. The next `rnaa run` begins them again"
        );
    }
    Ok(())
}
