//! Failed runs: one line for people, and an exit code for scripts.
use crate::run_state::is_ingest_failure;
use anyhow::Result;
use rnaa_storage::{Database, LibraryLayout, RunRecord, error::Failure, state::RunState};
use std::collections::HashSet;

/// Every failed run fails again until its data or a setting changes.
const NO_RETRY: i32 = 3;
/// At least one failed run may succeed when the command is repeated.
const RETRY: i32 = 4;
/// The runs are not to blame: the memory of this process is used up, and a fresh one goes on.
pub(crate) const FRESH_COMMAND: i32 = 5;

pub(crate) struct FailedRun<'a> {
    pub(crate) run: &'a RunRecord,
    pub(crate) stage: String,
    pub(crate) cause: String,
    pub(crate) failure: Failure,
    /// Its process ended or was told to, which says nothing about the run.
    pub(crate) interrupted: bool,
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
        let interrupted = job
            .as_ref()
            .is_some_and(|job| matches!(job.state.as_str(), "CANCELLED" | "INTERRUPTED"));
        Ok(Self {
            run,
            interrupted,
            stage,
            cause,
            failure,
        })
    }

    fn print(&self) {
        print(
            &self.run.run_accession,
            &self.stage,
            &self.cause,
            &self.failure,
        );
    }
}

fn print(accession: &str, stage: &str, cause: &str, failure: &Failure) {
    let class = serde_json::to_value(failure.class).unwrap_or_default();
    let cause = cause.split_whitespace().collect::<Vec<_>>().join(" ");
    let layout = failure.layout.as_ref().map_or_else(String::new, |advice| {
        let suggested = advice
            .suggested_layout
            .map_or("none", LibraryLayout::as_str);
        format!("; {}, suggested layout {suggested}", advice.evidence)
    });
    eprintln!(
        "failed: {accession} at {stage}: {cause} [{}: {failure}{layout}]",
        class.as_str().unwrap_or_default(),
    );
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

/// Print what `resolve` could not find, and return the error to end with.
pub(crate) fn report_unresolved(
    config: &rnaa_storage::ProjectConfig,
    resolved: &rnaa_storage::model::ResolvedProject,
) -> Option<RunFailures> {
    use rnaa_storage::RemoteFileKind;
    let has_files = |accession: &str| {
        config.download.fallback
            && resolved.runs.iter().any(|run| {
                run.run_accession == accession
                    && run
                        .remote_files
                        .iter()
                        .any(|file| file.kind != RemoteFileKind::Sra)
            })
    };
    let (served, without_files): (Vec<_>, Vec<_>) = resolved
        .failed_lookups
        .iter()
        .partition(|lookup| has_files(&lookup.accession));
    if let Some(first) = served.first() {
        eprintln!(
            "note: {} run(s) will use the FASTQ files from ENA, because NCBI did not offer a usable SRA archive; for example {}: {}",
            served.len(),
            first.accession,
            first.reason
        );
    }
    let failed: Vec<_> = resolved.unresolved.iter().chain(without_files).collect();
    for input in &failed {
        print(&input.accession, "resolve", &input.reason, &input.failure);
    }
    let retry = failed
        .iter()
        .any(|input| input.failure.class.may_succeed_on_retry());
    (!failed.is_empty()).then(|| {
        RunFailures::new(
            format!(
                "{} accession(s) cannot be used; the other runs are resolved. `rnaa remove ACCESSION` takes one out of the project",
                failed.len()
            ),
            &[],
            retry,
        )
    })
}

/// Join the result of the later steps with what `resolve` could not find.
pub(crate) fn with_unresolved(result: Result<()>, unresolved: Option<RunFailures>) -> Result<()> {
    let Some(unresolved) = unresolved else {
        return result;
    };
    match result {
        Ok(()) => Err(unresolved.into()),
        // A failure that may pass on its own decides the exit code.
        Err(error) if exit_code(&error) == NO_RETRY && unresolved.code == RETRY => {
            Err(error.context(unresolved))
        }
        Err(error) => Err(error),
    }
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
    if wants_fresh_command(error) {
        return FRESH_COMMAND;
    }
    error
        .downcast_ref::<RunFailures>()
        .map_or(1, |failures| failures.code)
}

pub(crate) fn wants_fresh_command(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<rnaa_storage::memory_turn::FreshCommandNeeded>()
        .is_some()
}
