//! Parse all requested overrides before persistence, recovery or automatic cleanup.
use crate::cli::{
    DownloadArgs, QuantArgs, RunArgs, parse_cleanup_mode, parse_cleanup_when,
    parse_download_preference, parse_fastq_retention,
};
use anyhow::{Result, bail};
use rnaa_core::{ProjectConfig, util::parse_size_bytes};

pub(super) fn quant(mut config: ProjectConfig, args: QuantArgs) -> Result<ProjectConfig> {
    if let Some(strand) = args.strand {
        config.quant.strand = strand;
    }
    if let Some(length) = args.single_fragment_length {
        config.quant.single_fragment_length = length;
    }
    if let Some(sd) = args.single_fragment_sd {
        config.quant.single_fragment_sd = sd;
    }
    if let Some(engine) = args.engine {
        config.quant.engine = engine;
    }
    if let Some(worker_budget) = args.worker_budget {
        if worker_budget == 0 {
            bail!("--worker-budget must be >= 1");
        }
        config.quant.worker_budget = worker_budget;
    }
    if let Some(threads) = args.threads {
        if threads == 0 {
            bail!("--threads must be >= 1");
        }
        config.quant.threads = threads;
    }
    if let Some(cache_mb) = args.match_cache_mb {
        config.quant.match_cache_mb = cache_mb;
    }
    if let Some(workers) = args.workers {
        config.quant.workers = workers;
    }
    if args.preprocess {
        config.quant.preprocess = true;
    }
    if let Some(fastq_retention) = args.fastq_retention {
        config.quant.fastq_retention = parse_fastq_retention(&fastq_retention)?;
    }
    if args.no_preprocess {
        config.quant.preprocess = false;
    }
    if args.preprocess_strict {
        config.quant.preprocess_strict = true;
    }
    if args.preprocess_bypass {
        config.quant.preprocess_strict = false;
    }
    if let Some(preprocess_max_mb) = args.preprocess_max_mb {
        config.quant.preprocess_max_input_mb = preprocess_max_mb;
    }
    if let Some(preprocess_threads) = args.preprocess_threads {
        if preprocess_threads == 0 {
            bail!("--preprocess-threads must be >= 1");
        }
        config.quant.preprocess_threads = preprocess_threads;
    }
    if let Some(cleanup) = args.cleanup {
        config.quant.cleanup = parse_cleanup_mode(&cleanup)?;
    }
    if let Some(when) = args.cleanup_on {
        config.quant.cleanup_on = parse_cleanup_when(&when)?;
    }
    if let Some(trash_days) = args.trash_days {
        config.quant.trash_days = trash_days;
    }

    config.validate()?;
    Ok(config)
}

pub(super) fn run(mut config: ProjectConfig, args: &RunArgs) -> Result<ProjectConfig> {
    if let Some(cache_mb) = args.match_cache_mb {
        config.quant.match_cache_mb = cache_mb;
    }
    if let Some(cleanup) = &args.cleanup {
        config.quant.cleanup = parse_cleanup_mode(cleanup)?;
    }
    if let Some(when) = &args.cleanup_on {
        config.quant.cleanup_on = parse_cleanup_when(when)?;
    }
    if let Some(days) = args.trash_days {
        config.quant.trash_days = days;
    }
    if let Some(fastq_retention) = &args.fastq_retention {
        config.quant.fastq_retention = parse_fastq_retention(fastq_retention)?;
    }
    if let Some(worker_budget) = args.worker_budget {
        if worker_budget == 0 {
            bail!("--worker-budget must be >= 1");
        }
        config.quant.worker_budget = worker_budget;
    }
    if let Some(preprocess_threads) = args.preprocess_threads {
        if preprocess_threads == 0 {
            bail!("--preprocess-threads must be >= 1");
        }
        config.quant.preprocess_threads = preprocess_threads;
    }
    if let Some(limit) = &args.storage_limit {
        parse_size_bytes(limit)?;
        config.storage.max_active_size = limit.clone();
    }
    config.validate()?;
    config.download.validate()?;
    validate_storage(&config)?;
    Ok(config)
}

pub(super) fn download(mut config: ProjectConfig, args: &DownloadArgs) -> Result<ProjectConfig> {
    if let Some(prefer) = &args.prefer {
        config.download.prefer = parse_download_preference(prefer)?;
    }
    if let Some(concurrency) = args.concurrency {
        config.download.concurrency = concurrency;
    }
    if let Some(limit) = &args.storage_limit {
        parse_size_bytes(limit)?;
        config.storage.max_active_size = limit.clone();
    }
    config.validate()?;
    config.download.validate()?;
    validate_storage(&config)?;
    Ok(config)
}

fn validate_storage(config: &ProjectConfig) -> Result<()> {
    if !config.storage.max_active_size.trim().is_empty() {
        parse_size_bytes(&config.storage.max_active_size)?;
    }
    Ok(())
}
