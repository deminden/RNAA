//! Starts the next runs as far as threads and memory allow.
use super::*;
use rnaa_ingest::quant::direct::{self, DirectMapping};

pub(super) struct Dispatch<'a> {
    pub(super) ctx: ProjectCtx<'a>,
    pub(super) reference: &'a ReferenceBundle,
    pub(super) budget: &'a SchedulerBudget,
    pub(super) state: &'a mut QuantSchedulerState,
    pub(super) runs: &'a [RunRecord],
    pub(super) eligibility: &'a quality::SchedulingEligibility,
    pub(super) extraction_needed: &'a HashSet<String>,
    pub(super) quant_heads: &'a HashMap<String, String>,
    pub(super) available_cpu: usize,
    pub(super) did_work: bool,
    /// Whether little memory is left, once that is known.
    pub(super) one_at_a_time: Option<bool>,
    /// Whether no run may begin now. Those that are mapped still get their estimates.
    pub(super) on_hold: bool,
}

impl<'a> Dispatch<'a> {
    pub(super) fn start(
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
        let mapped = self.is_mapped(run);
        let direct = if stage == JobStage::Extract && self.maps_directly(run) {
            self.prepare_index()?;
            Some(Arc::clone(&self.state.index_group))
        } else {
            None
        };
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
                if mapped {
                    config.quant.threads = threads;
                }
                let reference = reference.expect("quantification reference");
                let group = index.get().expect("initialized index group");
                process_quant_run(lease, &paths, &config, &reference, group, run)
                    .map(|_| ())
            }
            JobStage::Extract => {
                config.quant.preprocess_threads =
                    rnaa_ingest::extract::trimming_threads(threads).max(config.quant.preprocess_threads);
                let direct = direct.map(|index| DirectMapping { index, threads });
                crate::ingest::extraction::process(lease, ProjectCtx::new(&paths, &db, &config), &run, Some(threads), direct.as_ref())
            }
            JobStage::ExtractSource => {
                if let Err(error) = crate::ingest::extraction::process(lease, ProjectCtx::new(&paths, &db, &config), &run, None, None) {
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

    /// Whether the reads of an archive go from trimming to mapping without a file.
    fn maps_directly(&self, run: &RunRecord) -> bool {
        direct::suits_project(self.ctx.config) && direct::suits_run(run)
    }

    /// Whether the reads of this run are mapped, and the counts wait in memory.
    fn is_mapped(&self, run: &RunRecord) -> bool {
        direct::waits(&self.ctx.paths.root, &run.run_accession, None)
    }

    /// Whether the next run waits until the one that is mapped now is done, as this process
    /// is close to its limit.
    fn waits_for_memory(&mut self) -> Result<bool> {
        let tasks = &self.state.workers.tasks;
        if !tasks
            .iter()
            .any(|task| matches!(task.stage, JobStage::Extract | JobStage::Quant))
        {
            return Ok(false);
        }
        if let Some(known) = self.one_at_a_time {
            return Ok(known);
        }
        let limit = self.ctx.config.resources.limits()?.memory_bytes;
        let is_near =
            || process_memory::current_process_rss().is_some_and(|used| used > limit / 8 * 7);
        let near = is_near() && {
            process_memory::give_back();
            is_near()
        };
        self.one_at_a_time = Some(near);
        Ok(near)
    }

    fn prepare_index(&self) -> Result<()> {
        if self.state.index_group.get().is_some() {
            return Ok(());
        }
        let ProjectCtx { db, config, .. } = self.ctx;
        let selected = db.pin_reference(
            self.reference,
            config,
            rnaa_storage::references::ReferenceScope::Index,
        )?;
        let group = QuantIndexGroup::new(selected.index, config.quant.strand)?
            .with_unique_counts(config.quant.unique_counts)
            .with_resident_overhead(self.state.resident_bytes);
        self.state.index_group.get_or_init(|| group);
        Ok(())
    }

    pub(super) fn start_ready<'run>(
        &mut self,
        stage: JobStage,
        ready: impl IntoIterator<Item = &'run RunRecord>,
        eligible: &[RunState],
        threads: usize,
        workers: usize,
    ) -> Result<()> {
        let (mapped, ready): (Vec<_>, Vec<_>) =
            ready.into_iter().partition(|run| self.is_mapped(run));
        for run in mapped {
            // Only the estimates are left, and bootstraps if they are asked for.
            let threads = match stage == JobStage::Quant && self.ctx.config.quant.bootstraps > 0 {
                true => threads.min(self.available_cpu),
                false => 1,
            };
            if self.available_cpu < threads.max(1) {
                break;
            }
            self.start(stage, run, threads, eligible)?;
        }
        if self.on_hold {
            return Ok(());
        }
        let mut waiting = ready.len();
        let running_state = stage
            .running_state()
            .expect("worker stage has a running state");
        let mut running = self
            .runs
            .iter()
            .filter(|run| run.state == running_state)
            .count();
        for run in ready {
            if self.available_cpu < threads
                || running >= workers
                || stage == JobStage::Quant && self.waits_for_memory()?
            {
                break;
            }
            let starting = waiting.min(workers - running);
            // Counts depend on the number of mapping threads, through the sample of
            // fragment lengths. Runs in work borrow idle CPUs for the later steps.
            let fixed = stage == JobStage::Quant || self.others_wait(stage);
            let used = lend(self.available_cpu, threads, starting, fixed);
            waiting -= 1;
            running += usize::from(self.start(stage, run, used, eligible)?);
        }
        Ok(())
    }

    /// Runs in work may borrow the CPUs that nothing else waits for.
    pub(super) fn offer_idle(&self) {
        let counting = self.state.workers.tasks.iter();
        let counting = counting
            .filter(|task| task.stage == JobStage::Quant)
            .count();
        let idle = if self.waits(None) {
            0
        } else {
            self.available_cpu
        };
        rnaa_runtime::spare::offer(idle, counting);
    }

    /// Whether runs wait for CPUs in another stage than this one.
    pub(super) fn others_wait(&self, stage: JobStage) -> bool {
        self.waits(Some(stage))
    }

    pub(super) fn waits(&self, except: Option<JobStage>) -> bool {
        self.runs.iter().any(|run| {
            let next = match run.state {
                RunState::ExtractPending => JobStage::Extract,
                _ if self.extraction_needed.contains(&run.run_accession) => JobStage::Extract,
                RunState::Verified if self.ctx.config.quant.preprocess => JobStage::Preprocess,
                RunState::Verified | RunState::PreprocessDone => JobStage::Quant,
                _ => return false,
            };
            Some(next) != except
                && !self.state.attempted(&run.run_accession, next)
                && !self.state.awaits_source(&run.run_accession)
        })
    }

    pub(super) fn ready_reads(&self, stage: JobStage) -> impl Iterator<Item = &'a RunRecord> + '_ {
        self.runs.iter().filter(move |run| {
            let accession = &run.run_accession;
            !self.state.attempted(accession, stage)
                && !self.state.awaits_source(accession)
                && !self.extraction_needed.contains(accession)
        })
    }

    pub(super) fn preprocess(&mut self, reserve_for_counts: bool) -> Result<()> {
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

    pub(super) fn dispatch_fastq(&mut self) -> Result<()> {
        let config = self.ctx.config;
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
        let mapping = direct::suits_project(config)
            && (!self.extraction_needed.is_empty() || self.extractions() > 0);
        self.state
            .maintain_idle_index(counts_ready || mapping, config.resources.wait_seconds)?;
        if counts_ready {
            self.prepare_index()?;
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

    pub(super) fn extractions(&self) -> usize {
        let tasks = &self.state.workers.tasks;
        tasks
            .iter()
            .filter(|task| task.stage == JobStage::Extract)
            .count()
    }

    /// Whether the machine has room for one more extraction. Downloads need a CPU
    /// each, and half of the memory stays for the index and the counts.
    pub(super) fn room_beside(
        &self,
        run: &RunRecord,
        running: usize,
        threads: usize,
    ) -> Result<bool> {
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

    pub(super) fn extract(&mut self) -> Result<()> {
        if self.available_cpu == 0 || self.on_hold {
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
            |run: &RunRecord, trimming| rnaa_ingest::extract::cpu_threads(run, trimming, budget);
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
                && crate::ingest::source::Source::capture(db, run, config, None)?.is_none()
            {
                self.start(JobStage::ExtractSource, run, 1, &[run.state])?;
                continue;
            }
            let running = self.extractions();
            let mut wants = threads_for(run, trimming);
            if waiting == 1 && self.available_cpu > wants && !self.others_wait(JobStage::Extract) {
                // The trimming of a single run also takes the CPUs that would idle.
                let most = trimming.map(|_| self.available_cpu);
                wants = threads_for(run, most).min(self.available_cpu);
            }
            let mut fewest = rnaa_ingest::extract::fewest_cpu_threads(trimming.is_some(), budget);
            if self.maps_directly(run) {
                // Mapping takes most of the time.
                wants = wants.max(self.budget.quant_threads);
                fewest = fewest.max(wants / 2);
            }
            let beside = match budget <= rnaa_ingest::extract::SMALL_BUDGET {
                true => 1,
                false => waiting,
            };
            let threads_used = share(self.available_cpu, wants, fewest, beside);
            waiting = waiting.saturating_sub(1);
            if threads_used == 0
                || running > 0 && !self.room_beside(run, running, threads_used)?
                || self.waits_for_memory()?
            {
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
                    RunState::PreprocessDone,
                    RunState::QuantFailed,
                ],
            )?;
        }
        Ok(())
    }
}
