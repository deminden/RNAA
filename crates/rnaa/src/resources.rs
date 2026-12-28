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

/// Say once that a given number of threads or workers is not used, and why.
pub(crate) fn note_lowered_budgets(config: &ProjectConfig, budget: &SchedulerBudget) {
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    for note in lowered_budgets(config, budget, available) {
        eprintln!("note: {note}");
        tracing::warn!("{note}");
    }
}

pub(crate) fn lowered_budgets(
    config: &ProjectConfig,
    budget: &SchedulerBudget,
    available: usize,
) -> Vec<String> {
    let quant = &config.quant;
    let default = rnaa_storage::config::QuantConfig::default();
    let mut notes = Vec::new();
    if quant.worker_budget > budget.cpu_budget {
        notes.push(format!(
            "the worker budget is {} threads instead of {}, because this process may use {available} CPU thread(s). A batch system or a container decides this number; ask it for more CPUs",
            budget.cpu_budget, quant.worker_budget
        ));
    }
    // Defaults are lowered without a word.
    let trimming = if quant.preprocess {
        quant.preprocess_threads
    } else {
        0
    };
    for (name, asked, used, usual) in [
        (
            "quant.threads",
            quant.threads,
            budget.quant_threads,
            default.threads,
        ),
        (
            "quant.preprocess_threads",
            trimming,
            budget.preprocess_threads,
            default.preprocess_threads,
        ),
        (
            "quant.workers",
            quant.workers,
            budget.quant_workers,
            default.workers,
        ),
    ] {
        if asked > used && asked != usual {
            notes.push(format!(
                "{name} is {used} instead of {asked}, because the worker budget is {} threads",
                budget.cpu_budget
            ));
        }
    }
    notes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lowered_budget_names_both_numbers_and_the_reason() {
        let available = std::thread::available_parallelism().map_or(1, usize::from);
        let mut config = ProjectConfig::default();
        let notes = |config: &ProjectConfig| {
            lowered_budgets(config, &resolve_scheduler_budget(config), available)
        };
        assert!(notes(&config).is_empty());
        config.quant.worker_budget = available;
        assert!(notes(&config).is_empty());
        config.quant.worker_budget = available + 8;
        config.quant.threads = available + 3;
        let notes = notes(&config);
        assert_eq!(notes.len(), 2, "{notes:?}");
        assert!(notes[0].contains(&format!(
            "is {available} threads instead of {}",
            available + 8
        )));
        assert!(notes[1].contains("quant.threads"));
    }
}
