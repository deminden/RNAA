//! Parse all requested overrides before persistence, recovery or automatic cleanup.
use crate::cli::{DownloadOptions, QuantArgs, QuantOverrides, RunArgs};
use anyhow::Result;
use rnaa_storage::{ProjectConfig, config::QuantConfig, error::Condition};

fn positive_override(value: Option<usize>, flag: &str) -> Result<Option<usize>> {
    if value == Some(0) {
        return Err(
            Condition::InvalidConfiguration.with_message(format_args!("{flag} must be >= 1"))
        );
    }
    Ok(value)
}

pub(super) fn quant(mut config: ProjectConfig, args: &QuantArgs) -> Result<ProjectConfig> {
    let quant = &mut config.quant;
    quant.strand = args.strand.unwrap_or(quant.strand);
    quant.single_fragment_length = args
        .single_fragment_length
        .unwrap_or(quant.single_fragment_length);
    quant.single_fragment_sd = args.single_fragment_sd.unwrap_or(quant.single_fragment_sd);
    quant.workers = args.workers.unwrap_or(quant.workers);
    quant.preprocess_max_input_mb = args
        .preprocess_max_mb
        .unwrap_or(quant.preprocess_max_input_mb);
    quant.threads = positive_override(args.threads, "--threads")?.unwrap_or(quant.threads);
    apply_overrides(quant, &args.overrides)?;
    use_cpu_threads(&mut config, &args.overrides)?;
    set_layout_policy(&mut config, &args.overrides);
    let quant = &mut config.quant;
    quant.recount_before = args.recount.then(rnaa_storage::util::now_rfc3339);
    if args.preprocess {
        quant.preprocess = true;
    }
    if args.no_preprocess {
        quant.preprocess = false;
    }
    if args.preprocess_strict {
        quant.preprocess_strict = true;
    }
    if args.preprocess_bypass {
        quant.preprocess_strict = false;
    }

    config.validate()?;
    Ok(config)
}

pub(super) fn run(config: ProjectConfig, args: &RunArgs) -> Result<ProjectConfig> {
    if !(0.0..=1.0).contains(&args.min_success_fraction) {
        return Err(Condition::InvalidConfiguration
            .with_message("--min-success-fraction must be between 0 and 1"));
    }
    quant(download(config, &args.download)?, &args.quant)
}

/// One number for all downloads, and as many files at a time as suit it.
pub(crate) fn use_connections(config: &mut ProjectConfig, connections: usize) {
    config.download.connections = connections;
    // Files of common sizes gain little from more connections of their own.
    config.download.concurrency = connections.div_ceil(8).clamp(1, 8);
}

/// One number for everything that computes in this command.
fn use_cpu_threads(config: &mut ProjectConfig, args: &QuantOverrides) -> Result<()> {
    if let Some(threads) = positive_override(args.cpu_threads, "--cpu-threads")? {
        config.quant.worker_budget = threads;
        // A lower limit for all commands together would win.
        if config.resources.cpu_threads > 0 {
            config.resources.cpu_threads = config.resources.cpu_threads.max(threads as u64);
        }
    }
    Ok(())
}

fn set_layout_policy(config: &mut ProjectConfig, args: &QuantOverrides) {
    let policy = &mut config.extract.layout_mismatch;
    *policy = args.layout_mismatch.unwrap_or(*policy);
}

fn apply_overrides(quant: &mut QuantConfig, args: &QuantOverrides) -> Result<()> {
    quant.worker_budget =
        positive_override(args.worker_budget, "--worker-budget")?.unwrap_or(quant.worker_budget);
    quant.preprocess_threads = positive_override(args.preprocess_threads, "--preprocess-threads")?
        .unwrap_or(quant.preprocess_threads);
    quant.match_cache_mb = args.match_cache_mb.unwrap_or(quant.match_cache_mb);
    quant.fastq_retention = args.fastq_retention.unwrap_or(quant.fastq_retention);
    quant.unique_counts |= args.unique_counts;
    quant.bootstraps = args.bootstraps.unwrap_or(quant.bootstraps);
    quant.recount_bootstraps = args.bootstraps.is_some_and(|samples| samples > 0);
    // Zero says that the classes are enough, from which `deseq2` draws. So they must exist.
    quant.recount_classes = args.bootstraps == Some(0) && quant.keep_classes;
    quant.read_summary = args.read_summary.unwrap_or(quant.read_summary);
    quant.cleanup = args.cleanup.unwrap_or(quant.cleanup);
    quant.cleanup_on = args.cleanup_on.unwrap_or(quant.cleanup_on);
    quant.trash_days = args.trash_days.unwrap_or(quant.trash_days);
    Ok(())
}

pub(super) fn download(mut config: ProjectConfig, args: &DownloadOptions) -> Result<ProjectConfig> {
    config.download.order = args.order.unwrap_or(config.download.order);
    config.download.prefer = args.prefer.unwrap_or(config.download.prefer);
    config.download.fallback &= !args.no_fallback;
    if let Some(connections) = positive_override(args.connections, "--connections")? {
        use_connections(&mut config, connections);
    }
    config.download.concurrency = args.concurrency.unwrap_or(config.download.concurrency);
    config.download.parts = args.parts.unwrap_or(config.download.parts);
    with_storage_limit(config, args.storage_limit.as_deref())
}

fn with_storage_limit(mut config: ProjectConfig, limit: Option<&str>) -> Result<ProjectConfig> {
    if let Some(limit) = limit {
        config.storage.max_active_size = limit.to_owned();
    }
    config.validate()?;
    Ok(config)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{Cli, Commands};
    use clap::Parser;

    fn settings(options: &[&str], config: ProjectConfig) -> Result<ProjectConfig> {
        let arguments = ["rnaa", "run"].iter().chain(options);
        let Commands::Run(args) = Cli::try_parse_from(arguments)?.command else {
            unreachable!("the command is run");
        };
        run(config, &args)
    }

    #[test]
    fn one_number_each_for_downloads_and_processors() -> Result<()> {
        let mut limited = ProjectConfig::default();
        limited.resources.cpu_threads = 4;
        let config = settings(&["--connections", "24", "--cpu-threads", "12"], limited)?;
        assert_eq!(config.download.connections, 24);
        assert_eq!(config.download.concurrency, 3);
        assert_eq!(config.quant.worker_budget, 12);
        assert_eq!(config.resources.cpu_threads, 12);
        // No limit stays no limit, and the exact options win.
        let config = settings(
            &[
                "--connections",
                "200",
                "--concurrency",
                "2",
                "--cpu-threads",
                "3",
            ],
            ProjectConfig::default(),
        )?;
        assert_eq!(config.download.concurrency, 2);
        assert_eq!(config.resources.cpu_threads, 0);
        let config = settings(&["--connections", "1"], ProjectConfig::default())?;
        assert_eq!(config.download.concurrency, 1);
        for wrong in ["--connections", "--cpu-threads"] {
            assert!(settings(&[wrong, "0"], ProjectConfig::default()).is_err());
        }
        Ok(())
    }
}
