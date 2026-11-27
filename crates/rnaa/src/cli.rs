//! CLI arguments and conversion into typed workflow settings.
use anyhow::{Result, bail};
use clap::{Args, Parser, Subcommand};
use rnaa_storage::config::{
    Adjustment, CleanupMode, CleanupWhen, DownloadPreference, FastqRetention,
    MetadataMergeStrategy, ParsedSpec,
};
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::model::{ContrastSpec, CorrelationMethod, GeneSet, OutputMode};
use rnaa_storage::samplesheet::publication::ConflictPolicy;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "rnaa",
    version,
    about = "RNAA - Rust Nucleotide Alignment and Analytics"
)]
pub(crate) struct Cli {
    #[arg(long, global = true)]
    pub(crate) root: Option<PathBuf>,

    #[arg(long, global = true)]
    pub(crate) log_file: Option<PathBuf>,

    /// Print execution counters and phase timings to stderr when the command ends.
    #[arg(long, global = true, env = "RNAA_METRICS")]
    pub(crate) metrics: bool,

    /// Write execution counters and phase timings as JSON to this path.
    #[arg(long, global = true, env = "RNAA_METRICS_JSON", value_name = "PATH")]
    pub(crate) metrics_json: Option<PathBuf>,

    #[command(subcommand)]
    pub(crate) command: Commands,
}

impl Commands {
    /// Stable command name used in logs and execution metrics.
    pub(crate) fn name(&self) -> &'static str {
        match self {
            Self::Init(_) => "init",
            Self::Add(_) => "add",
            Self::Resolve(_) => "resolve",
            Self::Metadata(_) => "metadata",
            Self::Lineage(_) => "lineage",
            Self::Refs(_) => "refs",
            Self::Download(_) => "download",
            Self::Quant(_) => "quant",
            Self::Normalize(_) => "normalize",
            Self::Deseq2(_) => "deseq2",
            Self::Corr(_) => "corr",
            Self::Qc(_) => "qc",
            Self::Run(_) => "run",
            Self::Status { .. } => "status",
            Self::Storage(_) => "storage",
            Self::Jobs(_) => "jobs",
            Self::Doctor { .. } => "doctor",
            Self::Export(_) => "export",
            Self::Survey(_) => "survey",
            Self::Report(_) => "report",
        }
    }
}

#[derive(Subcommand, Debug)]
pub(crate) enum Commands {
    Init(InitArgs),
    Add(AddArgs),
    Resolve(ResolveArgs),
    Metadata(MetadataArgs),
    Lineage(LineageArgs),
    Refs(RefsArgs),
    Download(DownloadArgs),
    Quant(QuantArgs),
    Normalize(NormalizeArgs),
    Deseq2(Deseq2Args),
    Corr(CorrArgs),
    Qc(QcArgs),
    Run(RunArgs),
    Status {
        /// Emit a machine-readable project status report.
        #[arg(long)]
        json: bool,
    },
    Storage(StorageArgs),
    Jobs(JobsArgs),
    Doctor {
        /// Emit a machine-readable diagnostic report.
        #[arg(long)]
        json: bool,
    },
    Export(ExportArgs),
    Survey(SurveyArgs),
    /// Write a Markdown summary of an export (default: the newest one).
    Report(ReportArgs),
}

#[derive(Args, Debug)]
pub(crate) struct StorageArgs {
    /// Override the configured shared store location.
    #[arg(long, global = true)]
    pub(crate) shared_root: Option<PathBuf>,
    #[command(subcommand)]
    pub(crate) command: StorageCommand,
}
#[derive(Subcommand, Debug)]
pub(crate) enum StorageCommand {
    /// Preview byte-preserving shared views for sealed input, reference and numerical history.
    MigrateViews {
        #[arg(long)]
        apply: bool,
        /// Limit migration to these committed generations; repeat as needed.
        #[arg(long)]
        generation: Vec<String>,
    },
    /// Measure project bytes and distinguish incomplete generations and trash.
    Usage {
        #[arg(long)]
        include_shared: bool,
        #[arg(long)]
        details: bool,
    },
    /// Inspect, trash, restore or expire count-backed FASTQ/SRA inputs.
    Files {
        #[command(subcommand)]
        command: FileStorageCommand,
    },
    /// Inspect and collect unreachable project generations.
    Generations {
        #[command(subcommand)]
        command: GenerationStorageCommand,
    },
    /// Show store-wide catalog ownership and durable pins as JSON.
    Status,
    /// Preview collection; --apply moves unowned blobs to reversible trash.
    Gc(GcArgs),
    /// Restore a blob by SHA-256 or sha256:<digest> identity.
    Restore { blob: String },
}

#[derive(Args, Debug)]
pub(crate) struct GcArgs {
    #[arg(long)]
    pub(crate) apply: bool,
    /// Also delete trash whose original retention deadline has passed.
    #[arg(long)]
    pub(crate) purge_expired: bool,
    /// Retention for newly trashed items; cannot shorten existing deadlines.
    #[arg(long)]
    pub(crate) trash_days: Option<u64>,
}

#[derive(Subcommand, Debug)]
pub(crate) enum FileStorageCommand {
    Status,
    /// Preview input cleanup. Explicit --apply moves complete run groups to trash.
    Clean {
        #[arg(long, value_enum)]
        mode: Option<CleanupMode>,
        #[arg(long)]
        run: Option<String>,
        #[arg(long)]
        apply: bool,
        #[arg(long)]
        trash_days: Option<u64>,
    },
    /// Preview expiration of existing trash without selecting new input files.
    Gc {
        #[arg(long)]
        apply: bool,
        #[arg(long)]
        purge_expired: bool,
        #[arg(long)]
        run: Option<String>,
    },
    /// Restore the complete run operation containing this file trash identity.
    Restore {
        trash_id: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum GenerationStorageCommand {
    Status,
    /// Reversible cleanup of tracked unpublished data from stopped jobs.
    Unpublished {
        #[command(subcommand)]
        command: UnpublishedStorageCommand,
    },
    Gc(GcArgs),
    Restore {
        generation: String,
    },
    Keep {
        generation: String,
        #[arg(long, default_value = "manual")]
        label: String,
    },
    Unkeep {
        generation: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum UnpublishedStorageCommand {
    Status,
    Gc(GcArgs),
    /// Restore diagnostic files; the generation remains unpublished.
    Restore {
        generation: String,
    },
}

#[derive(Args, Debug)]
pub(crate) struct JobsArgs {
    #[command(subcommand)]
    pub(crate) command: JobsCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum JobsCommand {
    List {
        #[arg(long)]
        json: bool,
    },
    Cancel {
        attempt: String,
    },
}

#[derive(Args, Debug)]
pub(crate) struct InitArgs {
    #[arg(long)]
    pub(crate) config: Option<PathBuf>,
}

#[derive(Args, Debug)]
pub(crate) struct AddArgs {
    #[arg(long = "id")]
    pub(crate) ids: Vec<String>,

    #[arg(long = "sample")]
    pub(crate) samples: Vec<String>,

    #[arg(long = "include-sample")]
    pub(crate) include_samples: Vec<String>,

    #[arg(long = "exclude-sample")]
    pub(crate) exclude_samples: Vec<String>,

    #[arg(long = "where")]
    pub(crate) where_predicates: Vec<String>,

    #[arg(long = "exclude-where")]
    pub(crate) exclude_where_predicates: Vec<String>,

    #[arg(long = "metadata")]
    pub(crate) metadata: Vec<PathBuf>,

    #[arg(long, value_enum, default_value = "prefer_local")]
    pub(crate) merge_strategy: MetadataMergeStrategy,
}

#[derive(Args, Debug)]
pub(crate) struct ResolveArgs {
    #[arg(long)]
    pub(crate) force: bool,
    #[arg(long, value_enum, default_value = "fail")]
    pub(crate) metadata_conflicts: ConflictPolicy,
}

#[derive(Args, Debug)]
pub(crate) struct MetadataArgs {
    #[command(subcommand)]
    pub(crate) command: MetadataCommand,
}

#[derive(Args, Debug)]
pub(crate) struct LineageArgs {
    #[arg(long, value_enum)]
    pub(crate) group: Option<OutputGroup>,
    #[arg(long)]
    pub(crate) subject: Option<String>,
    /// Include the selected generations' immutable upstream history.
    #[arg(long)]
    pub(crate) history: bool,
    /// Include all committed request variants for the selected output subjects.
    #[arg(long)]
    pub(crate) all_requests: bool,
    /// Rehash payloads and validate authorized pruning; may read large files.
    #[arg(long)]
    pub(crate) verify: bool,
}

#[derive(Subcommand, Debug)]
pub(crate) enum MetadataCommand {
    /// Refresh generated fields while preserving deliberate sample metadata edits.
    Refresh {
        #[arg(long, value_enum, default_value = "fail")]
        conflicts: ConflictPolicy,
    },
    /// Show and verify the current immutable metadata publication.
    Show,
}

#[derive(Args, Debug)]
pub(crate) struct RefsArgs {
    #[command(subcommand)]
    pub(crate) command: RefsCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum RefsCommand {
    Prepare(RefsPrepareArgs),
}

#[derive(Args, Debug)]
pub(crate) struct RefsPrepareArgs {
    #[arg(long)]
    pub(crate) organism: Option<String>,
    #[arg(long)]
    pub(crate) ensembl: Option<String>,
    #[arg(long)]
    pub(crate) gtf: Option<PathBuf>,
    #[arg(long)]
    pub(crate) cdna: Option<PathBuf>,
}

#[derive(Args, Debug)]
pub(crate) struct DownloadArgs {
    #[arg(long)]
    pub(crate) concurrency: Option<usize>,
    #[arg(long = "storage-limit")]
    pub(crate) storage_limit: Option<String>,

    #[arg(long)]
    pub(crate) forever: bool,

    #[arg(long, value_enum)]
    pub(crate) prefer: Option<DownloadPreference>,
}

#[derive(Args, Debug, Clone)]
pub(crate) struct QuantOverrides {
    #[arg(long)]
    pub(crate) worker_budget: Option<usize>,
    /// Exact-match cache allowance across mapping threads of each run, MiB.
    #[arg(long)]
    pub(crate) match_cache_mb: Option<usize>,
    #[arg(long, value_enum)]
    pub(crate) fastq_retention: Option<FastqRetention>,
    #[arg(long)]
    pub(crate) preprocess_threads: Option<usize>,
    #[arg(long, value_enum)]
    pub(crate) cleanup: Option<CleanupMode>,
    #[arg(long, value_enum)]
    pub(crate) cleanup_on: Option<CleanupWhen>,
    #[arg(long)]
    pub(crate) trash_days: Option<u64>,
}

#[derive(Args, Debug, Clone)]
pub(crate) struct QuantArgs {
    #[arg(long, value_enum)]
    pub(crate) strand: Option<rnaa_storage::config::QuantStrand>,
    #[arg(long)]
    pub(crate) single_fragment_length: Option<f64>,
    #[arg(long)]
    pub(crate) single_fragment_sd: Option<f64>,
    #[arg(long)]
    pub(crate) threads: Option<usize>,
    #[arg(long)]
    pub(crate) workers: Option<usize>,
    #[arg(long, default_value_t = false, conflicts_with = "no_preprocess")]
    pub(crate) preprocess: bool,
    #[arg(long, default_value_t = false, conflicts_with = "preprocess")]
    pub(crate) no_preprocess: bool,
    #[arg(long, default_value_t = false, conflicts_with = "preprocess_bypass")]
    pub(crate) preprocess_strict: bool,
    #[arg(long, default_value_t = false, conflicts_with = "preprocess_strict")]
    pub(crate) preprocess_bypass: bool,
    #[arg(
        long = "preprocess-max-mb",
        help = "Maximum total decoded FASTQ input across preprocessing mates and lanes, MiB; 0 disables this additional cap"
    )]
    pub(crate) preprocess_max_mb: Option<usize>,
    #[command(flatten)]
    pub(crate) overrides: QuantOverrides,
}

#[derive(Args, Debug)]
pub(crate) struct Deseq2Args {
    /// Target significance level for independent filtering (default 0.10).
    #[arg(long, alias = "alpha")]
    pub(crate) independent_filter_alpha: Option<f64>,
    /// Non-negative log2 fold-change threshold for the Wald test.
    #[arg(long)]
    pub(crate) lfc_threshold: Option<f64>,
    /// Alternative hypothesis used with the threshold (default greater-abs).
    #[arg(long, value_enum)]
    pub(crate) lfc_alternative: Option<rnaa_storage::config::LfcAlternative>,
    /// Estimate shrunken log2 fold changes with ashr.
    #[arg(long, value_enum)]
    pub(crate) lfc_shrinkage: Option<rnaa_storage::config::LfcShrinkage>,
    /// Reduced formula for a likelihood-ratio test against the full design.
    #[arg(long)]
    pub(crate) reduced_design: Option<String>,
    #[arg(long)]
    pub(crate) design: Option<String>,
    #[arg(long = "contrast", num_args = 3)]
    pub(crate) contrast: Vec<String>,
}

#[derive(Args, Debug)]
pub(crate) struct NormalizeArgs {
    #[arg(long)]
    pub(crate) design: Option<String>,
}

#[derive(Args, Debug)]
pub(crate) struct CorrArgs {
    #[arg(long)]
    pub(crate) matrix: Option<String>,
    /// `residualize` (default) removes the nuisance model's effects from each
    /// gene before correlating; `none` correlates the matrix as is
    #[arg(long, value_enum)]
    pub(crate) adjust: Option<Adjustment>,
    /// Correlation nuisance model (`corr.model`), separate from the DE design.
    /// Default `~ batch + condition` also removes the condition effect, so group
    /// mean differences cannot create correlation; use `~ batch` to keep it
    #[arg(long)]
    pub(crate) model: Option<String>,
    #[arg(long)]
    pub(crate) method: Option<ParsedSpec<CorrelationMethod>>,
    /// Select genes: all, topvar:N, mean_gt:X, genes:PATH, regex:PATTERN, or biotype:TYPE
    #[arg(long)]
    pub(crate) geneset: Option<ParsedSpec<GeneSet>>,
    #[arg(long = "out")]
    pub(crate) out_spec: Option<ParsedSpec<OutputMode>>,
    #[arg(long = "module-gmt")]
    pub(crate) module_gmt: Option<PathBuf>,
    #[arg(long = "module-top", default_value_t = 500, requires = "module_gmt")]
    pub(crate) module_top: usize,
    #[arg(
        long = "module-min-size",
        default_value_t = 25,
        requires = "module_gmt"
    )]
    pub(crate) module_min_size: usize,
    /// Neighbours per gene in the mutual k-nearest-neighbour module graph.
    #[arg(
        long = "module-neighbors",
        default_value_t = rnaa_storage::config::DEFAULT_MODULE_NEIGHBORS,
        requires = "module_gmt"
    )]
    pub(crate) module_neighbors: usize,
    /// Detect modules as Louvain communities of the shared-nearest-neighbour
    /// graph at this resolution (opt-in; default: connected components).
    #[arg(long = "module-communities", requires = "module_gmt")]
    pub(crate) module_communities: Option<f64>,
    #[arg(
        long = "fgsea-permutations",
        default_value_t = 1000,
        requires = "module_gmt"
    )]
    pub(crate) fgsea_permutations: usize,
    #[arg(long = "fgsea-seed", default_value_t = 42, requires = "module_gmt")]
    pub(crate) fgsea_seed: u64,
    #[arg(long = "fgsea-min-size", default_value_t = 10, requires = "module_gmt")]
    pub(crate) fgsea_min_size: usize,
    #[arg(long = "fgsea-max-size", requires = "module_gmt")]
    pub(crate) fgsea_max_size: Option<usize>,
}

pub(crate) fn command_defaults<T: Args>(name: &'static str) -> Result<T> {
    let matches = T::augment_args(clap::Command::new(name)).try_get_matches_from([name])?;
    Ok(T::from_arg_matches(&matches)?)
}

#[derive(Args, Debug)]
pub(crate) struct QcArgs {
    #[command(subcommand)]
    pub(crate) command: QcCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum QcCommand {
    Reevaluate(QcReevaluateArgs),
}

#[derive(Args, Debug)]
pub(crate) struct QcReevaluateArgs {}

#[derive(Args, Debug)]
pub(crate) struct RunArgs {
    #[command(flatten)]
    pub(crate) overrides: QuantOverrides,
    #[arg(long, default_value_t = false)]
    pub(crate) no_download: bool,
    #[arg(long, default_value_t = false)]
    pub(crate) no_corr: bool,
    #[arg(long = "storage-limit")]
    pub(crate) storage_limit: Option<String>,
    /// Continue to analysis when at least this fraction of requested runs
    /// succeeded and passed QC (the rest are reported and excluded). 1.0
    /// restores the old all-or-nothing behaviour.
    #[arg(long = "min-success-fraction", default_value_t = 0.9)]
    pub(crate) min_success_fraction: f64,
}

#[derive(Clone, Copy, Debug, clap::ValueEnum, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum ExportFormat {
    Tsv,
    Csv,
    H5ad,
}

#[derive(Args, Debug)]
pub(crate) struct ExportArgs {
    /// tsv (default), csv, or h5ad (AnnData; with --what counts, normalized or vst).
    #[arg(long, value_enum, default_value = "tsv")]
    pub(crate) format: ExportFormat,
    /// Select analysis tables or transcripts from sealed quantification generations.
    #[arg(long, value_enum, default_value = "all")]
    pub(crate) what: crate::export::Selection,
    #[command(flatten)]
    pub(crate) validation: ExportValidationArgs,
}

#[derive(Args, Debug)]
pub(crate) struct ExportValidationArgs {
    /// Refuse results whose recorded cohort differs from the current active cohort.
    #[arg(long)]
    pub(crate) require_current_cohort: bool,
    /// Also check current cohort, QC eligibility, abundance inputs and selected reference.
    /// This does not check model settings or metadata values.
    #[arg(long)]
    pub(crate) require_current_admission: bool,
    /// Also compare recorded model designs with current used sample metadata.
    /// Other scientific settings and inputs are not fully revalidated.
    #[arg(long)]
    pub(crate) require_current_design: bool,
    /// Reconstruct current scientific requests; unprovable inputs fail closed.
    #[arg(long)]
    pub(crate) require_current: bool,
}

#[derive(Args, Debug)]
pub(crate) struct ReportArgs {
    /// Export directory to summarise; defaults to the project's newest export
    /// with analysis tables unless --project is used.
    pub(crate) export: Option<std::path::PathBuf>,
    /// Summarise the project's sealed analysis and current run QC.
    #[arg(long, conflicts_with = "export")]
    pub(crate) project: bool,
    /// Output file; defaults to `reports/project.md` for --project or a named export report.
    #[arg(long)]
    pub(crate) out: Option<std::path::PathBuf>,
    /// Adjusted p-value below which a gene counts as significant.
    #[arg(long, default_value_t = 0.1)]
    pub(crate) alpha: f64,
    /// Rows shown in each top-genes and top-pathways table.
    #[arg(long, default_value_t = 10)]
    pub(crate) top: usize,
}

#[derive(Args, Debug)]
pub(crate) struct SurveyArgs {
    #[arg(long)]
    pub(crate) stratify: Option<String>,
    #[command(flatten)]
    pub(crate) validation: ExportValidationArgs,
}

pub(crate) fn fastq_retention_label(value: FastqRetention) -> &'static str {
    match value {
        FastqRetention::Both => "both",
        FastqRetention::Original => "original",
        FastqRetention::Trimmed => "trimmed",
        FastqRetention::None => "none",
    }
}

pub(crate) fn validate_where_predicate(value: &str) -> Result<()> {
    let trimmed = value.trim();
    let valid = trimmed.contains("!=") || trimmed.contains('=');
    if !valid {
        bail!(
            "invalid where predicate '{}'; expected 'field=value' or 'field!=value'",
            value
        );
    }
    Ok(())
}

pub(crate) fn parse_cli_contrasts(items: &[String]) -> Result<Vec<ContrastSpec>> {
    if !items.len().is_multiple_of(3) {
        bail!(
            "contrast values must be provided in groups of 3: --contrast <factor> <level_a> <level_b>"
        );
    }
    let mut contrasts = Vec::new();
    for chunk in items.chunks(3) {
        contrasts.push(ContrastSpec::new(
            None,
            chunk[0].clone(),
            chunk[1].clone(),
            chunk[2].clone(),
        ));
    }
    Ok(contrasts)
}
