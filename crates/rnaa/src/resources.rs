//! Shared execution budget policy for ingest and analysis.
use rnaa_storage::ProjectConfig;

#[derive(Debug, Clone, Copy)]
pub(crate) struct SchedulerBudget {
    pub(crate) cpu_budget: usize,
    pub(crate) reserve_workers: usize,
    pub(crate) requested_worker_budget: usize,
    pub(crate) preprocess_threads: usize,
    pub(crate) quant_workers: usize,
    pub(crate) quant_threads: usize,
    pub(crate) deseq2_threads: usize,
    pub(crate) corr_threads: usize,
    pub(crate) download_workers: usize,
}

impl SchedulerBudget {
    pub(crate) fn preprocess_workers(&self, reserve_for_counts: bool) -> usize {
        let count_threads = usize::from(reserve_for_counts) * self.quant_threads;
        (self.cpu_budget - count_threads)
            .checked_div(self.preprocess_threads)
            .map_or(0, |workers| workers.max(1))
    }
}

pub(crate) fn resolve_scheduler_budget(config: &ProjectConfig) -> SchedulerBudget {
    let total_workers = std::thread::available_parallelism()
        .map(|value| value.get())
        .unwrap_or(1);
    let requested_worker_budget = config.quant.worker_budget.min(total_workers);
    let cpu_budget = config.quant.scheduler_cpu_budget(total_workers);
    let reserve_workers = if requested_worker_budget > 0 {
        0
    } else {
        total_workers - cpu_budget
    };
    let preprocess_threads = if config.quant.preprocess {
        config.quant.preprocess_threads.clamp(1, 16).min(cpu_budget)
    } else {
        0
    };
    let quant_threads = config.quant.threads.max(1).min(cpu_budget);
    let max_quant_workers = cpu_budget / quant_threads;
    let quant_workers = if config.quant.workers == 0 {
        max_quant_workers
    } else {
        config.quant.workers.min(max_quant_workers)
    };
    SchedulerBudget {
        cpu_budget,
        reserve_workers,
        requested_worker_budget,
        preprocess_threads,
        quant_workers,
        quant_threads,
        deseq2_threads: cpu_budget,
        corr_threads: if config.corr.threads == 0 {
            cpu_budget
        } else {
            config.corr.threads.max(1).min(cpu_budget)
        },
        download_workers: config.download.concurrency.max(1),
    }
}
