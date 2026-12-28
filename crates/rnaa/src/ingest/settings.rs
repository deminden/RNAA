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
    set_layout_policy(&mut config, &args.overrides);
    let quant = &mut config.quant;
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
