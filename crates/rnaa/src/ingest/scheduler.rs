//! Worker scheduling and joins; callers receive an outcome, not mutable worker state.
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
use rnaa_storage::{Database, ReferenceBundle, RunRecord};
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, OnceLock, mpsc};
use std::thread;
use std::time::{Duration, Instant};
mod sources;
#[cfg(test)]
mod tests;

struct RunningTask {
    stage: JobStage,
    handle: thread::JoinHandle<Result<()>>,
    threads_used: usize,
    db: Database,
    attempt_id: String,
    reconcile_run: Option<String>,
}

struct Workers {
    tasks: Vec<RunningTask>,
    completed: mpsc::Receiver<thread::ThreadId>,
    notify: mpsc::Sender<thread::ThreadId>,
    ready: HashSet<thread::ThreadId>,
}

impl Default for Workers {
    fn default() -> Self {
        let (notify, completed) = mpsc::channel();
        Self {
            tasks: Vec::new(),
            completed,
            notify,
            ready: HashSet::new(),
        }
    }
}

struct NotifyOnExit(mpsc::Sender<thread::ThreadId>);

impl Drop for NotifyOnExit {
    fn drop(&mut self) {
        let _ = self.0.send(thread::current().id());
    }
}

impl Workers {
    fn spawn(
        &self,
        work: impl FnOnce() -> Result<()> + Send + 'static,
    ) -> thread::JoinHandle<Result<()>> {
        let notify = self.notify.clone();
        thread::spawn(move || {
            let _completion = NotifyOnExit(notify);
            work()
        })
    }

    fn wait(&mut self, limit: Duration) {
        if let Ok(worker) = self.completed.recv_timeout(limit) {
            self.ready.insert(worker);
        }
    }

    fn take_ready(&mut self) -> HashSet<thread::ThreadId> {
        self.ready.extend(self.completed.try_iter());
        std::mem::take(&mut self.ready)
    }

    fn reap(&mut self) -> Result<Vec<(String, String)>> {
        let ready = self.take_ready();
        let mut completed = Vec::new();
        for stage in WORKER_STAGES {
            for task in self.tasks.extract_if(.., |task| {
                task.stage == stage
                    && (ready.contains(&task.handle.thread().id()) || task.handle.is_finished())
            }) {
                task.handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("worker thread panicked"))??;
                if let Some(run) = task.reconcile_run {
                    completed.push((run, task.attempt_id));
                }
            }
        }
        Ok(completed)
    }
}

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
    cleanup_done: HashSet<(String, String)>,
    pipeline: Option<Arc<download::Pipeline>>,
}

// Worker completion order and the bits used to track attempts by run.
const WORKER_STAGES: [JobStage; 4] = [
    JobStage::ExtractSource,
    JobStage::Extract,
    JobStage::Preprocess,
    JobStage::Quant,
];
const BLOCKED_STAGES: u8 = (1 << WORKER_STAGES.len()) - 1;

fn stage_flag(stage: JobStage) -> u8 {
    1 << WORKER_STAGES
        .iter()
        .position(|&worker| worker == stage)
        .expect("unsupported quant scheduler stage")
}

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
            (repair || quant || (cleanup && run.state == RunState::QuantDone)).then_some(accession)
        })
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

impl Drop for Workers {
    fn drop(&mut self) {
        // An error in the driver must not detach remaining workers. Request
        // cancellation first for every sibling, then retain their ownership and
        // resource lifetimes until all actual work has stopped.
        for task in &self.tasks {
            if let Err(error) = task.db.cancel_job(&task.attempt_id) {
                tracing::warn!(attempt=%task.attempt_id,%error,"cannot request worker cancellation during scheduler shutdown");
            }
        }
        for task in self.tasks.drain(..) {
            match task.handle.join() {
                Ok(Ok(())) => {}
                Ok(Err(error)) => {
                    tracing::warn!(attempt=%task.attempt_id,%error,"worker ended during scheduler shutdown")
                }
                Err(_) => {
                    tracing::warn!(attempt=%task.attempt_id,"worker panicked during scheduler shutdown")
                }
            }
        }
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
        ..Default::default()
    };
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
        if let Some(pipeline) = &scheduler_state.pipeline {
            pipeline.set_busy(!quant_scheduler_is_idle(db, config, &scheduler_state)?);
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
    let extraction_needed = pending_extraction(paths, db, config, state, &runs)?;
    let cleanup = !state.has_workers()
        && config.quant.cleanup != rnaa_storage::CleanupMode::None
        && config.quant.cleanup_on != rnaa_storage::CleanupWhen::Never;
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
        available_cpu: scheduler.cpu_budget.saturating_sub(state.cpu_in_use()),
        state,
        runs: &runs,
        eligibility: &eligibility,
        extraction_needed: &extraction_needed,
        quant_heads: &quant_heads,
        did_work: source_work.unwrap_or(false),
    };
    pass.dispatch_fastq()?;
    pass.extract()?;
    let dispatched = pass.did_work;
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
    for run in runs {
        if run.state != RunState::QuantDone
            || state.awaits_source(&run.run_accession)
            || !eligibility.allows(&run.run_accession)
        {
            continue;
        }
        let Some(generation) = heads.get(&run.run_accession) else {
            continue;
        };
        let key = (run.run_accession.clone(), generation.clone());
        if state.cleanup_done.contains(&key) {
            continue;
        }
        match rnaa_ingest::cleanup::TrashCleaner.try_completed_run(db, config, &run.run_accession) {
            Ok(true) => {
                state.cleanup_done.insert(key);
            }
            Ok(false) => {}
            Err(error) => {
                tracing::warn!(run=%run.run_accession, error=%error, "completed count inputs held during cleanup");
                state.cleanup_done.insert(key);
            }
        }
    }
    Ok(())
}

/// CPUs for the next extraction, or 0 to wait. Fewer than it `wants` are fine only
/// if the others would stay idle otherwise: a single run waits for all of them.
fn share(available: usize, wants: usize, fewest: usize, waiting: usize, beside: bool) -> usize {
    let several = waiting > 1;
    if several && available >= 2 * fewest && available < wants + fewest {
        available.div_ceil(2).min(wants)
    } else if available >= wants {
        wants
    } else if available >= fewest && (several || beside) {
        available
    } else {
        0
    }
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
            };
        if needed {
            extraction_needed.insert(run.run_accession.clone());
        }
    }
    Ok(extraction_needed)
}

fn extraction_queued(state: RunState) -> bool {
    matches!(state, RunState::ExtractPending | RunState::ExtractFailed)
}

struct Dispatch<'a> {
    ctx: ProjectCtx<'a>,
    reference: &'a ReferenceBundle,
    budget: &'a SchedulerBudget,
    state: &'a mut QuantSchedulerState,
    runs: &'a [RunRecord],
    eligibility: &'a quality::SchedulingEligibility,
    extraction_needed: &'a HashSet<String>,
    quant_heads: &'a HashMap<String, String>,
    available_cpu: usize,
    did_work: bool,
}

impl<'a> Dispatch<'a> {
    fn start(
        &mut self,
        stage: JobStage,
        run: &RunRecord,
        threads: usize,
        eligible: &[RunState],
    ) -> Result<bool> {
        let Some(lease) =
            JobLease::try_acquire(self.ctx.db, stage, Some(&run.run_accession), eligible)?
        else {
            return Ok(false);
        };
        self.state.record_attempt(&run.run_accession, stage);
        let paths = self.ctx.paths.clone();
        let mut config = self.ctx.config.clone();
        let reference = (stage == JobStage::Quant).then(|| self.reference.clone());
        let index = Arc::clone(&self.state.index_group);
        let resident_bytes = self.state.resident_bytes;
        let reconcile = stage == JobStage::ExtractSource
            || (stage == JobStage::Extract && self.quant_heads.contains_key(&run.run_accession));
        let run = run.clone();
        let db = self.ctx.db.clone();
        let attempt_id = lease.attempt_id().into();
        let reconcile_run = reconcile.then(|| run.run_accession.clone());
        let handle = self.state.workers.spawn(move || match stage {
            JobStage::Preprocess => {
                config.quant.preprocess_threads = threads;
                process_preprocess_run(lease, &paths, &config, run, resident_bytes, index)
                    .map(|_| ())
            }
            JobStage::Quant => {
                let reference = reference.expect("quantification reference");
                let group = index.get().expect("initialized index group");
                process_quant_run(lease, &paths, &config, &reference, group, run).map(|_| ())
            }
            JobStage::Extract => {
                super::extraction::process(lease, ProjectCtx::new(&paths, &db, &config), &run, Some(threads))
            }
            JobStage::ExtractSource => {
                if let Err(error) = super::extraction::process(lease, ProjectCtx::new(&paths, &db, &config), &run, None) {
                    tracing::warn!(%error, "archive source selection failed; prior outputs preserved");
                }
                Ok(())
            }
            _ => unreachable!("unsupported quant scheduler stage"),
        });
        self.state.workers.tasks.push(RunningTask {
            stage,
            handle,
            threads_used: threads,
            db: self.ctx.db.clone(),
            attempt_id,
            reconcile_run,
        });
        self.available_cpu = self.available_cpu.saturating_sub(threads);
        self.did_work = true;
        Ok(true)
    }

    fn start_ready<'run>(
        &mut self,
        stage: JobStage,
        ready: impl IntoIterator<Item = &'run RunRecord>,
        eligible: &[RunState],
        threads: usize,
        workers: usize,
    ) -> Result<()> {
        let running_state = stage
            .running_state()
            .expect("worker stage has a running state");
        let mut running = self
            .runs
            .iter()
            .filter(|run| run.state == running_state)
            .count();
        for run in ready {
            if self.available_cpu < threads || running >= workers {
                break;
            }
            running += usize::from(self.start(stage, run, threads, eligible)?);
        }
        Ok(())
    }

    fn ready_reads(&self, stage: JobStage) -> impl Iterator<Item = &'a RunRecord> + '_ {
        self.runs.iter().filter(move |run| {
            let accession = &run.run_accession;
            !self.state.attempted(accession, stage)
                && !self.state.awaits_source(accession)
                && !self.extraction_needed.contains(accession)
        })
    }

    fn preprocess(&mut self, reserve_for_counts: bool) -> Result<()> {
        let ProjectCtx { db, config, .. } = self.ctx;
        if !config.quant.preprocess {
            return Ok(());
        }
        let mut preprocess_ready = Vec::new();
        for run in self.ready_reads(JobStage::Preprocess) {
            if run.state == RunState::PreprocessFailed
                || preprocessing_needed(db, self.eligibility, run)?
            {
                preprocess_ready.push(run);
            }
        }
        self.start_ready(
            JobStage::Preprocess,
            preprocess_ready,
            &[
                RunState::Verified,
                RunState::PreprocessFailed,
                RunState::PreprocessDone,
                RunState::QuantDone,
            ],
            self.budget.preprocess_threads,
            self.budget.preprocess_workers(reserve_for_counts),
        )
    }

    fn dispatch_fastq(&mut self) -> Result<()> {
        let ProjectCtx { db, config, .. } = self.ctx;
        let reference = self.reference;
        let quant_states = if config.quant.preprocess {
            [RunState::PreprocessDone, RunState::QuantFailed]
        } else {
            [RunState::Verified, RunState::QuantFailed]
        };
        let quant_ready = self
            .ready_reads(JobStage::Quant)
            .filter(|run| {
                quant_states.contains(&run.state) && self.eligibility.allows(&run.run_accession)
            })
            .collect::<Vec<_>>();
        // Give a full wave of counts priority when at least one prepared
        // library will stay queued. Draining a short queue can leave the
        // index idle between preprocessing completions and force reloads.
        let preprocess_first = quant_ready.len() <= self.budget.quant_workers;
        if preprocess_first {
            self.preprocess(!quant_ready.is_empty())?;
        }
        let counts_ready = !quant_ready.is_empty();
        self.state
            .maintain_idle_index(counts_ready, config.resources.wait_seconds)?;
        if counts_ready && self.state.index_group.get().is_none() {
            let selected = db.pin_reference(
                reference,
                config,
                rnaa_storage::references::ReferenceScope::Index,
            )?;
            let group = QuantIndexGroup::new(selected.index, config.quant.strand)?
                .with_unique_counts(config.quant.unique_counts)
                .with_resident_overhead(self.state.resident_bytes);
            self.state.index_group.get_or_init(|| group);
        }
        self.start_ready(
            JobStage::Quant,
            quant_ready,
            &quant_states,
            self.budget.quant_threads,
            self.budget.quant_workers,
        )?;
        if !preprocess_first {
            self.preprocess(false)?;
        }
        Ok(())
    }

    fn extractions(&self) -> usize {
        let tasks = &self.state.workers.tasks;
        tasks
            .iter()
            .filter(|task| task.stage == JobStage::Extract)
            .count()
    }

    /// Whether the machine has room for one more extraction. Downloads need a CPU
    /// each, and half of the memory stays for the index and the counts.
    fn room_beside(&self, run: &RunRecord, running: usize, threads: usize) -> Result<bool> {
        let config = self.ctx.config;
        let limits = config.resources.limits()?;
        let pending =
            |run: &RunRecord| matches!(run.state, RunState::Resolved | RunState::Downloading);
        let downloads = match self.state.pipeline {
            Some(_) => self.runs.iter().filter(|run| pending(run)).count(),
            None => 0,
        }
        .min(self.budget.download_workers);
        let cpu = self.state.cpu_in_use() + threads + downloads;
        let memory = rnaa_ingest::extract::memory_bytes(run, config, threads)?;
        Ok(cpu as u64 <= limits.cpu_threads
            && memory.saturating_mul(running as u64 + 1) <= limits.memory_bytes / 2)
    }

    fn extract(&mut self) -> Result<()> {
        if self.available_cpu == 0 {
            return Ok(());
        }
        let ProjectCtx { db, config, .. } = self.ctx;
        let budget = self.budget.cpu_budget;
        let extraction_needed = self.extraction_needed;
        // Reads are trimmed while they are decoded, except for joined mates.
        let trimming = config
            .quant
            .preprocess
            .then_some(self.budget.preprocess_threads);
        let threads_for =
            |run: &RunRecord| rnaa_ingest::extract::cpu_threads(run, trimming, budget);
        let candidates = self
            .runs
            .iter()
            .filter(|run| extraction_needed.contains(&run.run_accession));
        let refresh = candidates
            .clone()
            .map(|run| run.run_accession.as_str())
            .filter(|run| {
                self.quant_heads.contains_key(*run)
                    && !self.state.attempted(run, JobStage::ExtractSource)
            });
        let extract_heads: HashSet<_> = db
            .generation_heads_for_subjects(OutputGroup::Extract, refresh)?
            .into_iter()
            .map(|head| head.subject)
            .collect();
        let mut waiting = candidates.clone().count();
        // Only runs with counts and no prior source-refresh attempt were queried.
        // FASTQ consumers that were ready have started before this archive work.
        for run in candidates {
            if self.available_cpu >= 1
                && extract_heads.contains(&run.run_accession)
                && super::source::Source::capture(db, run, config, None)?.is_none()
            {
                self.start(JobStage::ExtractSource, run, 1, &[run.state])?;
                continue;
            }
            let running = self.extractions();
            let threads_used = share(
                self.available_cpu,
                threads_for(run),
                rnaa_ingest::extract::fewest_cpu_threads(trimming.is_some(), budget),
                waiting,
                running > 0,
            );
            waiting = waiting.saturating_sub(1);
            if threads_used == 0 || running > 0 && !self.room_beside(run, running, threads_used)? {
                break;
            }
            self.start(
                JobStage::Extract,
                run,
                threads_used,
                &[
                    RunState::ExtractPending,
                    RunState::ExtractFailed,
                    RunState::Verified,
                    RunState::PreprocessFailed,
                    RunState::QuantFailed,
                ],
            )?;
        }
        Ok(())
    }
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
