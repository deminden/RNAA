//! Failed runs: one line for people, and an exit code for scripts.
use crate::run_state::is_ingest_failure;
use anyhow::Result;
use rnaa_storage::{Database, LibraryLayout, RunRecord, error::Failure, state::RunState};
use std::collections::HashSet;

/// Every failed run fails again until its data or a setting changes.
const NO_RETRY: i32 = 3;
/// At least one failed run may succeed when the command is repeated.
const RETRY: i32 = 4;

pub(crate) struct FailedRun<'a> {
    pub(crate) run: &'a RunRecord,
    pub(crate) stage: String,
    pub(crate) cause: String,
    pub(crate) failure: Failure,
}

impl<'a> FailedRun<'a> {
    pub(crate) fn read(db: &Database, run: &'a RunRecord) -> Result<Self> {
        let job = db.latest_run_job(&run.run_accession)?;
        let cause = run
            .last_error
            .clone()
            .or_else(|| job.as_ref()?.last_error.clone())
            .unwrap_or_else(|| "no cause was recorded; see logs/".into());
        let stage = match run.state {
            RunState::DownloadFailed => "download",
            RunState::ExtractFailed => "extract",
            RunState::PreprocessFailed => "preprocess",
            RunState::QuantFailed => "quant",
            _ => job.as_ref().map_or("ingest", |job| job.stage.as_str()),
        }
        .into();
        let failure = db.run_failure(&run.run_accession, &cause)?;
        Ok(Self {
            run,
            stage,
            cause,
            failure,
        })
    }

    fn print(&self) {
        let class = serde_json::to_value(self.failure.class).unwrap_or_default();
        let cause = self.cause.split_whitespace().collect::<Vec<_>>().join(" ");
        let layout = self
            .failure
            .layout
            .as_ref()
            .map_or_else(String::new, |advice| {
                let suggested = advice
                    .suggested_layout
                    .map_or("none", LibraryLayout::as_str);
                format!("; {}, suggested layout {suggested}", advice.evidence)
            });
        eprintln!(
            "failed: {} at {}: {cause} [{}: {}{layout}]",
            self.run.run_accession,
            self.stage,
            class.as_str().unwrap_or_default(),
            self.failure
        );
    }
}

/// Print one line for each run whose layout was taken from its reads, and for each
/// that failed in ingest or in a source worker.
pub(crate) fn report<'a>(
    db: &Database,
    runs: &'a [RunRecord],
    failed_sources: &HashSet<String>,
) -> Result<Vec<FailedRun<'a>>> {
    let failed = runs
        .iter()
        .filter(|run| is_ingest_failure(run.state) || failed_sources.contains(&run.run_accession))
        .map(|run| FailedRun::read(db, run))
        .collect::<Result<Vec<_>>>()?;
    for run in runs {
        if let Some(change) = run.layout_change() {
            eprintln!(
                "layout: {}: {}, used as {}: {}",
                run.run_accession, change.evidence, run.library_layout, change.rule
            );
        }
    }
    failed.iter().for_each(FailedRun::print);
    Ok(failed)
}

/// The final error of a command in which runs failed.
#[derive(Debug)]
pub(crate) struct RunFailures {
    message: String,
    code: i32,
}

impl RunFailures {
    /// `retry` adds other work that may succeed later.
    pub(crate) fn new(message: String, failed: &[FailedRun<'_>], retry: bool) -> Self {
        let retry = retry
            || failed
                .iter()
                .any(|failed| failed.failure.class.may_succeed_on_retry());
        Self {
            message,
            code: if retry { RETRY } else { NO_RETRY },
        }
    }
}

impl std::fmt::Display for RunFailures {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}
impl std::error::Error for RunFailures {}

pub(crate) fn exit_code(error: &anyhow::Error) -> i32 {
    error
        .downcast_ref::<RunFailures>()
        .map_or(1, |failures| failures.code)
}
