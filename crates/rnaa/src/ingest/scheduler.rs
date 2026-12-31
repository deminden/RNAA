//! Worker scheduling and joins; callers receive an outcome, not mutable worker state.
mod dispatch;
use dispatch::*;
mod workers;
use crate::context::ProjectCtx;
use crate::ingest::preprocess::process_preprocess_run;
use crate::ingest::quant::process_quant_run;
use crate::ingest::recovery::InterruptedDependencies;
use crate::progress::{ProgressPrinter, print_run_progress};
use crate::quality;
use crate::resources::SchedulerBudget;
use anyhow::Result;
use rnaa_ingest::{download, quant::QuantIndexGroup};
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::jobs::{JobLease, JobStage};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ReferenceBundle, RunRecord, memory_turn, process_memory};
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};
use workers::{BLOCKED_STAGES, RunningTask, Workers, stage_flag};
mod sources;
#[cfg(test)]
mod tests;

#[derive(Default)]
struct QuantSchedulerState {
    workers: Workers,
    index_group: Arc<OnceLock<QuantIndexGroup>>,
    index_idle_until: Option<Instant>,
    resident_bytes: u64,
    observed_extract: HashMap<String, HashSet<String>>,
    attempts: HashMap<String, u8>,
    reconcile_sources: HashSet<String>,
    failed_sources: HashSet<String>,
    interrupted: InterruptedDependencies,
    failed_dependencies: HashSet<String>,
    /// Counted runs whose reads are deleted, or cannot be.
    cleaned: HashSet<String>,
    pipeline: Option<Arc<download::Pipeline>>,
    /// Processors have nothing to do, and no run waits for them.
    hungry: bool,
    /// The only run that is counted for now, as it stepped aside in the last command.
    alone: Option<String>,
}

// Worker completion order and the bits used to track attempts by run.

impl QuantSchedulerState {
    fn maintain_idle_index(&mut self, counts_ready: bool, wait_seconds: u64) -> Result<()> {
        let tasks = &self.workers.tasks;
        if !counts_ready
            && !tasks.iter().any(|task| task.stage == JobStage::Quant)
            && let Some(group) = self.index_group.get()
        {
            // Local preprocessors can release the graph when admission needs
            // memory. Bound the idle period for work in other processes.
            if !tasks.is_empty()
                && tasks.iter().all(|task| task.stage == JobStage::Preprocess)
                && self.observed_extract.is_empty()
                && group.has_resident_index()
            {
                let grace = Duration::from_secs(2).min(Duration::from_secs(wait_seconds) / 2);
                let now = Instant::now();
                if now < *self.index_idle_until.get_or_insert(now + grace) {
                    return Ok(());
                }
            }
            group.release_idle()?;
        }
        self.index_idle_until = None;
        Ok(())
    }

    fn attempted(&self, run: &str, stage: JobStage) -> bool {
        self.attempts
            .get(run)
            .is_some_and(|&flags| flags & stage_flag(stage) != 0)
    }

    fn record_attempt(&mut self, run: &str, stage: JobStage) {
        *self.attempts.entry(run.into()).or_default() |= stage_flag(stage);
    }

    fn eligibility_candidates<'a>(
        &'a self,
        runs: &'a [RunRecord],
        cleanup: bool,
    ) -> impl Iterator<Item = &'a str> {
        runs.iter().filter_map(move |run| {
            let accession = run.run_accession.as_str();
            let repair = matches!(run.state, RunState::PreprocessDone | RunState::QuantDone)
                && !self.attempted(accession, JobStage::Preprocess);
            let quant = matches!(run.state, RunState::PreprocessDone | RunState::QuantFailed)
                && !self.attempted(accession, JobStage::Quant);
            (repair || quant || (cleanup && self.to_clean(run))).then_some(accession)
        })
    }

    fn to_clean(&self, run: &RunRecord) -> bool {
        run.state == RunState::QuantDone && !self.cleaned.contains(&run.run_accession)
    }

    fn has_workers(&self) -> bool {
        !self.workers.tasks.is_empty()
    }

    fn cpu_in_use(&self) -> usize {
        self.workers
            .tasks
            .iter()
            .map(|task| task.threads_used)
            .sum()
    }

    fn awaits_source(&self, run: &str) -> bool {
        self.interrupted.contains(run)
            || self.failed_dependencies.contains(run)
            || self.observed_extract.contains_key(run)
            || self.reconcile_sources.contains(run)
            || self.workers.tasks.iter().any(|task| {
                task.stage == JobStage::ExtractSource && task.reconcile_run.as_deref() == Some(run)
            })
    }
}

pub(crate) struct QuantPhaseSummary {
    pub(crate) did_work: bool,
    pub(crate) attempted_runs: HashSet<String>,
    pub(crate) failed_sources: HashSet<String>,
    pub(crate) failed_dependencies: HashSet<String>,
}

#[derive(Default)]
pub(crate) struct QuantPreparation {
    pub(crate) blocked_runs: HashSet<String>,
    pub(crate) observed_sources: Vec<rnaa_storage::jobs::JobAttempt>,
    pub(crate) interrupted: InterruptedDependencies,
    pub(crate) failed_dependencies: HashSet<String>,
    pub(crate) resident_bytes: u64,
    /// Set when this command also downloads.
    pub(crate) pipeline: Option<Arc<download::Pipeline>>,
}

pub(crate) fn drive_quant_phase<F>(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    reference: &rnaa_storage::ReferenceBundle,
    scheduler: &SchedulerBudget,
    preparation: QuantPreparation,
    mut external_step: F,
) -> Result<QuantPhaseSummary>
where
    F: FnMut() -> Result<(bool, bool)>,
{
    let mut scheduler_state = QuantSchedulerState {
        attempts: preparation
            .blocked_runs
            .into_iter()
            .map(|run| (run, BLOCKED_STAGES))
            .collect(),
        interrupted: preparation.interrupted,
        failed_dependencies: preparation.failed_dependencies,
        resident_bytes: preparation.resident_bytes,
        pipeline: preparation.pipeline,
        alone: memory_turn::begin(paths),
        ..Default::default()
    };
    #[cfg(debug_assertions)]
    hold_memory(scheduler_state.alone.is_some());
    for job in preparation.observed_sources {
        sources::remember(db, &mut scheduler_state, job)?;
    }
    let started_at = std::time::Instant::now();
    let mut last_progress = started_at;
    let mut printer = ProgressPrinter::new();
    let mut show_progress = || {
        print_run_progress(
            paths,
            db,
            config,
            scheduler,
            started_at.elapsed(),
            &mut printer,
        )
    };
    show_progress()?;

    let mut did_work = false;
    loop {
        if last_progress.elapsed() >= Duration::from_secs(10) {
            show_progress()?;
            last_progress = std::time::Instant::now();
        }
        let scheduled = schedule_quant_iteration(
            paths,
            db,
            config,
            reference,
            scheduler,
            &mut scheduler_state,
        )?;
        did_work |= scheduled;
        rnaa_runtime::usage::PROCESSORS.set(scheduler_state.cpu_in_use());
        if memory_turn::is_over(&paths.root) {
            // The runs in work come to their end, and nothing else begins.
            if scheduler_state.has_workers() {
                scheduler_state.workers.wait(Duration::from_secs(2));
                continue;
            }
            rnaa_runtime::usage::PROCESSORS.set(0);
            return Err(memory_turn::end(paths)?.into());
        }
        if let Some(pipeline) = &scheduler_state.pipeline {
            pipeline.set_busy(!quant_scheduler_is_idle(db, config, &scheduler_state)?);
            pipeline.set_hungry(scheduler_state.hungry, &config.download);
        }
        let (external_did_work, pending_external_work) = external_step()?;
        did_work |= external_did_work;
        if external_did_work {
            last_progress = std::time::Instant::now();
            show_progress()?;
        }
        if !pending_external_work && quant_scheduler_is_idle(db, config, &scheduler_state)? {
            break;
        }
        if !external_did_work
            && (!scheduled || scheduler_state.cpu_in_use() >= scheduler.cpu_budget)
        {
            // External workers and downloads still require periodic observation.
            // With free processors, look soon for the next complete download.
            let hungry = scheduler_state.pipeline.is_some()
                && scheduler_state.cpu_in_use() < scheduler.cpu_budget;
            let poll = Duration::from_millis(if hungry { 250 } else { 2000 });
            let wait = scheduler_state.index_idle_until.map_or(poll, |until| {
                poll.min(until.saturating_duration_since(Instant::now()))
            });
            scheduler_state.workers.wait(wait);
        }
    }

    rnaa_runtime::usage::PROCESSORS.set(0);
    show_progress()?;

    Ok(QuantPhaseSummary {
        did_work,
        attempted_runs: scheduler_state.attempts.into_keys().collect(),
        failed_sources: scheduler_state.failed_sources,
        failed_dependencies: scheduler_state.failed_dependencies,
    })
}

/// For tests: act like a process with memory from earlier runs, which a fresh one lacks.
#[cfg(debug_assertions)]
fn hold_memory(fresh: bool) {
    let megabytes = std::env::var("RNAA_TEST_HELD_MB").ok();
    if let Some(megabytes) = megabytes.and_then(|text| text.parse::<usize>().ok())
        && !fresh
    {
        std::mem::forget(vec![1_u8; megabytes << 20]);
    }
}

fn schedule_quant_iteration(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    reference: &rnaa_storage::ReferenceBundle,
    scheduler: &SchedulerBudget,
    state: &mut QuantSchedulerState,
) -> Result<bool> {
    let completed = state.workers.reap()?;
    sources::completed(db, state, completed)?;
    if memory_turn::is_over(&paths.root) {
        return Ok(false);
    }
    if !state.has_workers() {
        db.recover_jobs()?;
        db.recover_generations()?;
    }

    let mut runs = sources::observe(db, state)?;
    let source_work = sources::reconcile(paths, db, config, reference, state)?;
    if source_work.is_some() {
        // Reconciliation can restore artifacts or update run states even when
        // no additional source work was staged.
        runs = db.list_active_runs_for_progress()?;
    }
    download::sort_runs(&mut runs, config);
    if let Some(alone) = &state.alone {
        runs.retain(|run| run.run_accession == *alone);
    }
    let extraction_needed = pending_extraction(paths, db, config, state, &runs)?;
    // A run that is counted again has reads again.
    let counted: HashSet<_> = runs
        .iter()
        .filter(|run| run.state == RunState::QuantDone)
        .map(|run| run.run_accession.as_str())
        .collect();
    state.cleaned.retain(|run| counted.contains(run.as_str()));
    let cleanup = config.quant.cleanup != rnaa_storage::CleanupMode::None
        && config.quant.cleanup_on != rnaa_storage::CleanupWhen::Never
        && runs.iter().any(|run| state.to_clean(run));
    let eligibility = quality::SchedulingEligibility::read(
        db,
        config,
        state.eligibility_candidates(&runs, cleanup),
    )?;
    let quant_heads = if cleanup {
        db.generation_heads_for_group(OutputGroup::Quant)?
    } else {
        db.generation_heads_for_subjects(
            OutputGroup::Quant,
            extraction_needed.iter().map(String::as_str),
        )?
    }
    .into_iter()
    .map(|head| (head.subject, head.generation_id))
    .collect();
    if cleanup {
        cleanup_completed_counts(db, config, state, &runs, &eligibility, &quant_heads)?;
    }
    let mut pass = Dispatch {
        ctx: ProjectCtx::new(paths, db, config),
        reference,
        budget: scheduler,
        available_cpu: scheduler
            .cpu_budget
            .saturating_sub(state.cpu_in_use() + rnaa_runtime::spare::borrowed()),
        state,
        runs: &runs,
        eligibility: &eligibility,
        extraction_needed: &extraction_needed,
        quant_heads: &quant_heads,
        did_work: source_work.unwrap_or(false),
        one_at_a_time: None,
        on_hold: rnaa_storage::hold::is_set(paths),
    };
    pass.dispatch_fastq()?;
    pass.extract()?;
    pass.state.hungry = pass.available_cpu > 0 && !pass.on_hold && !pass.waits(None);
    pass.offer_idle();
    let (mut dispatched, on_hold) = (pass.did_work, pass.on_hold);
    if !dispatched && !on_hold && !state.has_workers() && state.alone.take().is_some() {
        // It is counted, or cannot be now.
        memory_turn::all_together(&paths.root);
        dispatched = true;
    }
    let recovered =
        state
            .interrupted
            .poll(db, paths, config, reference, &mut state.failed_dependencies)?;
    Ok(dispatched || recovered)
}

fn cleanup_completed_counts(
    db: &Database,
    config: &ProjectConfig,
    state: &mut QuantSchedulerState,
    runs: &[RunRecord],
    eligibility: &quality::SchedulingEligibility,
    heads: &HashMap<String, String>,
) -> Result<()> {
    let before = state.cleaned.len();
    for run in runs {
        if !state.to_clean(run)
            || state.awaits_source(&run.run_accession)
            || !eligibility.allows(&run.run_accession)
        {
            continue;
        }
        if !heads.contains_key(&run.run_accession) {
            continue;
        }
        let key = run.run_accession.clone();
        match rnaa_ingest::cleanup::TrashCleaner.try_completed_run(db, config, &run.run_accession) {
            Ok(true) => {
                state.cleaned.insert(key);
            }
            Ok(false) => {}
            Err(error) => {
                tracing::warn!(run=%run.run_accession, error=%error, "completed count inputs held during cleanup");
                state.cleaned.insert(key);
            }
        }
    }
    if state.cleaned.len() > before {
        let left: Vec<_> = runs.iter().filter(|run| state.to_clean(run)).collect();
        let files = left.iter().flat_map(|run| &run.remote_files);
        let bytes: u64 = files.filter_map(|file| file.bytes).sum();
        tracing::info!(
            "deleted the reads of {} counted run(s); {} are left, whose downloads had {}",
            state.cleaned.len() - before,
            left.len(),
            rnaa_runtime::usage::gigabytes(bytes)
        );
    }
    Ok(())
}

/// CPUs for the next extraction, or 0 to wait for the `fewest` that it needs. The
/// counts beside it can take minutes, so it does not wait for all that it `wants`.
fn share(available: usize, wants: usize, fewest: usize, waiting: usize) -> usize {
    if waiting > 1 && available >= 2 * fewest && available < wants + fewest {
        available.div_ceil(2).min(wants)
    } else if available >= fewest.min(wants) {
        available.min(wants)
    } else {
        0
    }
}

/// Most CPUs that one run can use well.
const MAX_RUN_THREADS: usize = 16;

/// CPUs for the next of `starting` runs that need `threads` each: also those that
/// would stay idle otherwise, unless the number is `fixed`.
fn lend(available: usize, threads: usize, starting: usize, fixed: bool) -> usize {
    if fixed {
        return threads;
    }
    (available / starting.max(1)).clamp(threads, MAX_RUN_THREADS.max(threads))
}

fn pending_extraction(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    state: &QuantSchedulerState,
    runs: &[RunRecord],
) -> Result<HashSet<String>> {
    let mut extraction_needed = HashSet::new();
    for run in runs {
        if state.attempted(&run.run_accession, JobStage::Extract)
            || state.awaits_source(&run.run_accession)
            || !download::sra_selected(run, config.download.prefer)
        {
            continue;
        }
        let needed = extraction_queued(run.state)
            || matches!(
                run.state,
                RunState::Verified | RunState::PreprocessFailed | RunState::QuantFailed
            ) && match super::source::Source::capture(db, run, config, None)? {
                Some(source) => super::source::decoding_needed(db, paths, config, run, &source)?,
                None => true,
            }
            || run.state == RunState::PreprocessDone
                && super::source::counts_lost(db, paths, config, run)?;
        if needed {
            extraction_needed.insert(run.run_accession.clone());
        }
    }
    Ok(extraction_needed)
}

fn extraction_queued(state: RunState) -> bool {
    matches!(state, RunState::ExtractPending | RunState::ExtractFailed)
}

fn preprocessing_needed(
    db: &Database,
    eligibility: &quality::SchedulingEligibility,
    run: &RunRecord,
) -> Result<bool> {
    Ok(run.state == RunState::Verified
        || (run.state == RunState::PreprocessDone || run.state == RunState::QuantDone)
            && eligibility.needs_repair(db, &run.run_accession)?)
}

fn quant_scheduler_is_idle(
    db: &Database,
    config: &ProjectConfig,
    state: &QuantSchedulerState,
) -> Result<bool> {
    if state.has_workers() || !state.reconcile_sources.is_empty() || !state.interrupted.is_empty() {
        return Ok(false);
    }
    let runs = db.list_active_runs_for_progress()?;
    let eligibility = quality::SchedulingEligibility::read(
        db,
        config,
        state.eligibility_candidates(&runs, false),
    )?;
    let mut downloading = Vec::new();
    for run in &runs {
        if state.failed_sources.contains(&run.run_accession)
            || state.failed_dependencies.contains(&run.run_accession)
        {
            continue;
        }
        if run.state == RunState::Downloading {
            downloading.push(run.run_accession.as_str());
            continue;
        }
        if matches!(
            run.state,
            RunState::ExtractRunning | RunState::PreprocessRunning | RunState::QuantRunning
        ) {
            return Ok(false);
        }
        if extraction_queued(run.state)
            && !state.attempted(&run.run_accession, JobStage::Extract)
            && download::sra_selected(run, config.download.prefer)
        {
            return Ok(false);
        }
        if config.quant.preprocess {
            if !state.attempted(&run.run_accession, JobStage::Preprocess)
                && preprocessing_needed(db, &eligibility, run)?
            {
                return Ok(false);
            }
            if run.state == RunState::PreprocessDone
                && !state.attempted(&run.run_accession, JobStage::Quant)
                && eligibility.allows(&run.run_accession)
            {
                return Ok(false);
            }
        } else if run.state == RunState::Verified
            && !state.attempted(&run.run_accession, JobStage::Quant)
        {
            return Ok(false);
        }
    }
    Ok(db
        .generation_heads_for_subjects(OutputGroup::Quant, downloading)?
        .is_empty())
}
