//! Arguments of the commands that download and count.
use super::*;

#[derive(Args, Debug)]
pub(crate) struct DownloadArgs {
    #[command(flatten)]
    pub(crate) options: DownloadOptions,

    /// Keep running and wait for new work.
    #[arg(long)]
    pub(crate) forever: bool,
}

/// Options that `--connections` and `--cpu-threads` make unnecessary for most.
const FINE_TUNING: &str = "Fine tuning (--connections and --cpu-threads are usually enough)";

#[derive(Args, Debug)]
#[command(next_help_heading = "Download")]
pub(crate) struct DownloadOptions {
    /// Connections of all downloads together. By default RNAA measures how many are
    /// worthwhile and uses those.
    #[arg(long, value_name = "N", help_heading = "Speed")]
    pub(crate) connections: Option<usize>,
    /// Runs downloaded at the same time (default 2, or one for every 8 --connections).
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) concurrency: Option<usize>,
    /// Connections for each large file at the start, 1 to 64 (default 8); 1 does not
    /// divide files.
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) parts: Option<usize>,
    /// Pause new downloads above this project size, such as 100GB.
    #[arg(long = "storage-limit", help_heading = "Disk space")]
    pub(crate) storage_limit: Option<String>,

    /// Preferred source when a run offers both: FASTQ files of ENA (default) or SRA archives.
    #[arg(long, value_enum)]
    pub(crate) prefer: Option<DownloadPreference>,
    /// Fail a run that the preferred source lacks or refuses, instead of using the other source.
    #[arg(long)]
    pub(crate) no_fallback: bool,

    /// Which run comes first: the largest download (default), or by accession.
    #[arg(long, value_enum)]
    pub(crate) order: Option<rnaa_storage::config::RunOrder>,
}

#[derive(Args, Debug, Clone)]
#[command(next_help_heading = "Trimming and quantification")]
pub(crate) struct QuantOverrides {
    /// Also count, per gene and library orientation, the fragments that belong
    /// to that gene only.
    #[arg(long, default_value_t = false)]
    pub(crate) unique_counts: bool,
    /// Draw this number of bootstrap samples with the counts, and count runs without them
    /// again. Tests of isoforms do not need it: `deseq2` draws samples from the read
    /// classes that counting keeps. 0 draws none, and counts only runs again that lack
    /// these classes.
    #[arg(long)]
    pub(crate) bootstraps: Option<u32>,
    /// What to record about mapped and dropped reads (default compact).
    #[arg(long, value_enum)]
    pub(crate) read_summary: Option<rnaa_storage::config::ReadSummaryDetail>,
    /// What to do with a run whose declared layout does not fit its reads: refuse it (default),
    /// use the layout that the reads show, or also pair joined mates by their order.
    #[arg(long, value_enum)]
    pub(crate) layout_mismatch: Option<rnaa_storage::config::LayoutPolicy>,
    /// CPU threads that this command may use. By default nearly all of the machine or
    /// of the batch job.
    #[arg(
        long,
        value_name = "N",
        help_heading = "Speed",
        conflicts_with = "worker_budget"
    )]
    pub(crate) cpu_threads: Option<usize>,
    /// CPU threads for trimming and quantification together; 0 is automatic (default).
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) worker_budget: Option<usize>,
    /// Exact-match cache allowance across mapping threads of each run, MiB (default 256).
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) match_cache_mb: Option<usize>,
    /// FASTQ files to keep after quantification (default both).
    #[arg(long, value_enum, help_heading = "Disk space")]
    pub(crate) fastq_retention: Option<FastqRetention>,
    /// Trimming threads per run, at most 16 (default 3; idle threads are used too).
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) preprocess_threads: Option<usize>,
    /// Inputs to move to trash after quantification (default none).
    #[arg(long, value_enum, help_heading = "Disk space")]
    pub(crate) cleanup: Option<CleanupMode>,
    /// When to clean up (default success).
    #[arg(long, value_enum, help_heading = "Disk space")]
    pub(crate) cleanup_on: Option<CleanupWhen>,
    /// Days to keep trashed inputs (default 7); 0 deletes them at once.
    #[arg(long, help_heading = "Disk space")]
    pub(crate) trash_days: Option<u64>,
}

#[derive(Args, Debug, Clone)]
#[command(next_help_heading = "Trimming and quantification")]
pub(crate) struct QuantArgs {
    /// Library orientation (default unstranded); `auto` infers it for each run.
    #[arg(long, value_enum)]
    pub(crate) strand: Option<rnaa_storage::config::QuantStrand>,
    /// Mean fragment length for single-end reads (default 200).
    #[arg(long)]
    pub(crate) single_fragment_length: Option<f64>,
    /// Fragment length standard deviation for single-end reads (default 20).
    #[arg(long)]
    pub(crate) single_fragment_sd: Option<f64>,
    /// Mapping threads per run (default 2; idle threads are used too).
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) threads: Option<usize>,
    /// Runs quantified at the same time; derived from the CPU budget by default.
    #[arg(long, help_heading = FINE_TUNING, hide_short_help = true)]
    pub(crate) workers: Option<usize>,
    /// Trim adapters and check read quality first.
    #[arg(long, default_value_t = false, conflicts_with = "no_preprocess")]
    pub(crate) preprocess: bool,
    /// Quantify the original reads (default).
    #[arg(long, default_value_t = false, conflicts_with = "preprocess")]
    pub(crate) no_preprocess: bool,
    /// Fail a run when trimming fails (default).
    #[arg(long, default_value_t = false, conflicts_with = "preprocess_bypass")]
    pub(crate) preprocess_strict: bool,
    /// Quantify the original reads of a run when trimming fails.
    #[arg(long, default_value_t = false, conflicts_with = "preprocess_strict")]
    pub(crate) preprocess_bypass: bool,
    #[arg(
        long = "preprocess-max-mb",
        help = "Maximum total decoded FASTQ input across preprocessing mates and lanes, MiB; 0 disables this additional cap"
    )]
    pub(crate) preprocess_max_mb: Option<usize>,
    /// Count all selected runs again, also those with valid counts.
    #[arg(long, default_value_t = false)]
    pub(crate) recount: bool,
    #[command(flatten)]
    pub(crate) overrides: QuantOverrides,
}

#[derive(Args, Debug)]
pub(crate) struct QuantCommand {
    /// Say which runs would be counted and why, and change nothing.
    #[arg(long, default_value_t = false)]
    pub(crate) dry_run: bool,
    #[command(flatten)]
    pub(crate) options: QuantArgs,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, clap::ValueEnum)]
pub(crate) enum LastStep {
    Download,
    Quant,
    Normalize,
    Deseq2,
    Corr,
}

#[derive(Args, Debug)]
pub(crate) struct RunArgs {
    /// Check the runs, tables, design, contrasts, disk and memory, say what the command
    /// would do, and change nothing.
    #[arg(long, default_value_t = false)]
    pub(crate) dry_run: bool,
    /// Last step to run. `quant` stops after counting: it needs no sample metadata and
    /// no design, and ends with the exit codes of `rnaa quant`.
    #[arg(long, value_enum, default_value = "corr")]
    pub(crate) until: LastStep,
    /// Work on the runs that are resolved, without looking the accessions up again.
    #[arg(long, hide = true)]
    pub(crate) no_resolve: bool,
    /// End with exit code 5 when a fresh process should go on, instead of starting it.
    #[arg(long, hide = true)]
    pub(crate) end_for_memory: bool,
    /// Use only reads that are already downloaded.
    #[arg(long, default_value_t = false)]
    pub(crate) no_download: bool,
    /// Skip the correlation step; the same as --until deseq2.
    #[arg(long, default_value_t = false, conflicts_with = "until")]
    pub(crate) no_corr: bool,
    /// Continue to analysis when at least this fraction of requested runs
    /// succeeded and passed QC (the rest are reported and excluded). 1.0
    /// requires every run to succeed.
    #[arg(long = "min-success-fraction", default_value_t = 0.9)]
    pub(crate) min_success_fraction: f64,
    #[command(flatten)]
    pub(crate) download: DownloadOptions,
    #[command(flatten)]
    pub(crate) quant: QuantArgs,
}

impl RunArgs {
    pub(crate) fn last_step(&self) -> LastStep {
        if self.no_corr {
            LastStep::Deseq2
        } else {
            self.until
        }
    }
}
