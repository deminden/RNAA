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

const EXAMPLES: &str = "\
Counts of public runs:
  rnaa --root project init
  rnaa --root project add SRP000001 --where library_strategy=RNA-Seq
  rnaa --root project refs prepare
  rnaa --root project run --until quant
  rnaa --root project export --per-run counts

Differential expression, with a table that has run_accession and condition:
  rnaa --root project add --metadata samples.tsv
  rnaa --root project resolve
  rnaa --root project deseq2 --design '~ condition' --contrast condition treated control
  rnaa --root project export --what de

`rnaa status` shows the state and the next step; `--json` is for programs. Settings are in
rnaa.toml in the project. Results are printed to stdout as `name<TAB>value`; notes, warnings and
errors go to stderr. Repeating a command continues where it stopped.

Exit codes: 0 success; 1 the command failed; 2 wrong command line; 3 runs failed and would fail
again; 4 runs failed and repeating the command may help.

Guide: https://github.com/deminden/RNAA/blob/main/docs/guide.md";

#[derive(Parser, Debug)]
#[command(
    name = "rnaa",
    version,
    about = "RNAA - Rust Nucleotide Alignment and Analytics",
    after_help = EXAMPLES
)]
pub(crate) struct Cli {
    /// Project directory (default: the current directory).
    #[arg(long, global = true, help_heading = "Global options")]
    pub(crate) root: Option<PathBuf>,

    /// Write the log here instead of `logs/<command>.log` in the project.
    #[arg(long, global = true, help_heading = "Global options")]
    pub(crate) log_file: Option<PathBuf>,

    /// Print execution counters and phase timings to stderr when the command ends.
    // A job must not die because of `RNAA_METRICS=1`.
    #[arg(long, global = true, env = "RNAA_METRICS",
        value_parser = clap::builder::FalseyValueParser::new(), help_heading = "Global options")]
    pub(crate) metrics: bool,

    /// Write execution counters and phase timings as JSON to this path.
    #[arg(
        long,
        global = true,
        env = "RNAA_METRICS_JSON",
        value_name = "PATH",
        help_heading = "Global options"
    )]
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
            Self::Remove(_) => "remove",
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
    /// Create a project in the --root directory.
    Init(InitArgs),
    /// Add accessions, sample filters and metadata tables to the project.
    Add(AddArgs),
    /// Forget accessions, filters or metadata tables that were added, or list them.
    Remove(RemoveArgs),
    /// Look up the added accessions and write the sample sheet.
    Resolve(ResolveArgs),
    /// Refresh or show the sample metadata.
    Metadata(MetadataArgs),
    /// Show the inputs and settings behind each result as JSON.
    Lineage(LineageArgs),
    /// Prepare the reference transcriptome and its index.
    Refs(RefsArgs),
    /// Download the reads of the resolved runs.
    ///
    /// No run is quantified meanwhile. To count runs while others download, use
    /// `rnaa run --until quant`, which takes the same options.
    Download(DownloadArgs),
    /// Quantify transcripts, trimming the reads first if requested.
    ///
    /// Works on runs that are already downloaded. `rnaa run --until quant` takes the
    /// same options and also downloads: it starts with the first complete run while
    /// the others still arrive.
    Quant(QuantArgs),
    /// Write gene counts, size factors and VST values without testing.
    Normalize(NormalizeArgs),
    /// Test differential expression with DESeq2's method.
    Deseq2(Deseq2Args),
    /// Compute gene co-expression, optionally with modules and pathways.
    Corr(CorrArgs),
    /// Apply changed QC limits to runs that are already trimmed.
    Qc(QcArgs),
    /// Run every step at once: resolve, download, quantify, normalise and correlate.
    ///
    /// Runs are extracted, trimmed and counted as soon as they are complete, while
    /// others still download. `--until quant` stops after counting. It takes the
    /// options of `download` and `quant`; they hold for this command only.
    Run(RunArgs),
    /// Show the progress and state of the project.
    Status {
        /// Emit a machine-readable project status report.
        #[arg(long)]
        json: bool,
        /// Also list every run, result directory and QC decision.
        #[arg(long, conflicts_with = "json")]
        details: bool,
        /// Print a table with the trimmed, mapped and dropped reads of every run instead.
        #[arg(long, conflicts_with_all = ["json", "details"])]
        reads: bool,
    },
    /// Measure, clean up and restore project and shared storage.
    Storage(StorageArgs),
    /// List or cancel jobs.
    Jobs(JobsArgs),
    /// Check the project, configuration, resources and tools.
    Doctor {
        /// Emit a machine-readable diagnostic report.
        #[arg(long)]
        json: bool,
        /// Replace a damaged project catalog by the newest good copy of it.
        #[arg(long, conflicts_with = "json")]
        repair: bool,
    },
    /// Write result tables as TSV, CSV or AnnData.
    Export(ExportArgs),
    /// Export the results as one bundle, optionally by a metadata column.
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
    /// Measure project bytes and distinguish incomplete generations and trash.
    Usage {
        /// Also measure the shared store.
        #[arg(long)]
        include_shared: bool,
        /// List the individual entries.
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
    Restore {
        /// SHA-256 of the blob.
        blob: String,
    },
}

#[derive(Args, Debug)]
pub(crate) struct GcArgs {
    /// Make the change; without this only a preview is shown.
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
    /// List trashed FASTQ and SRA files as JSON.
    Status,
    /// Preview input cleanup. Explicit --apply moves complete run groups to trash.
    Clean {
        /// Which inputs to clean.
        #[arg(long, value_enum)]
        mode: Option<CleanupMode>,
        /// Only this run accession.
        #[arg(long)]
        run: Option<String>,
        /// Make the change; without this only a preview is shown.
        #[arg(long)]
        apply: bool,
        /// Days to keep the trashed files.
        #[arg(long)]
        trash_days: Option<u64>,
    },
    /// Preview expiration of existing trash without selecting new input files.
    Gc {
        /// Make the change; without this only a preview is shown.
        #[arg(long)]
        apply: bool,
        /// Permanently delete trash past its deadline.
        #[arg(long)]
        purge_expired: bool,
        /// Only this run accession.
        #[arg(long)]
        run: Option<String>,
    },
    /// Restore the complete run operation containing this file trash identity.
    Restore {
        /// Trash identity shown by `storage files status`.
        trash_id: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum GenerationStorageCommand {
    /// List project generations and trash as JSON.
    Status,
    /// Reversible cleanup of tracked unpublished data from stopped jobs.
    Unpublished {
        #[command(subcommand)]
        command: UnpublishedStorageCommand,
    },
    /// Preview collection; --apply moves unused generations to trash.
    Gc(GcArgs),
    /// Restore a trashed generation.
    Restore {
        /// Generation identity.
        generation: String,
    },
    /// Protect a generation from collection.
    Keep {
        /// Generation identity.
        generation: String,
        /// Name for this protection.
        #[arg(long, default_value = "manual")]
        label: String,
    },
    /// Remove that protection.
    Unkeep {
        /// Generation identity.
        generation: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum UnpublishedStorageCommand {
    /// List unpublished generations as JSON.
    Status,
    /// Preview collection; --apply moves unpublished data to trash.
    Gc(GcArgs),
    /// Restore diagnostic files; the generation remains unpublished.
    Restore {
        /// Generation identity.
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
    /// List recent job attempts.
    List {
        /// Emit JSON.
        #[arg(long)]
        json: bool,
    },
    /// Ask a running job to stop.
    Cancel {
        /// Attempt identity shown by `jobs list`.
        attempt: String,
    },
}

#[derive(Args, Debug)]
pub(crate) struct InitArgs {
    /// Start from this configuration file.
    #[arg(long)]
    pub(crate) config: Option<PathBuf>,
    /// Create the project although its directory is on a network or cluster filesystem,
    /// where the project catalog can be damaged.
    #[arg(long, default_value_t = false)]
    pub(crate) allow_network_filesystem: bool,
}

#[derive(Args, Debug)]
pub(crate) struct RemoveArgs {
    /// Accessions or local runs to forget. Without any argument, list everything that
    /// the project was given.
    #[arg(value_name = "ACCESSION")]
    pub(crate) accessions: Vec<String>,

    /// The same as ACCESSION.
    #[arg(long = "id", alias = "sample")]
    pub(crate) ids: Vec<String>,

    /// Forget an --include-sample.
    #[arg(long = "include-sample")]
    pub(crate) include_samples: Vec<String>,

    /// Forget an --exclude-sample.
    #[arg(long = "exclude-sample")]
    pub(crate) exclude_samples: Vec<String>,

    /// Forget a --where filter.
    #[arg(long = "where")]
    pub(crate) where_predicates: Vec<String>,

    /// Forget an --exclude-where filter.
    #[arg(long = "exclude-where")]
    pub(crate) exclude_where_predicates: Vec<String>,

    /// Forget a metadata table, by its file name or its number in the list.
    #[arg(long = "metadata", value_name = "TABLE")]
    pub(crate) metadata: Vec<String>,
}

#[derive(Args, Debug)]
pub(crate) struct AddArgs {
    /// Accessions of runs, experiments, samples, studies or submissions.
    #[arg(value_name = "ACCESSION", conflicts_with = "fastq")]
    pub(crate) accessions: Vec<String>,

    /// The same as ACCESSION; repeat as needed.
    #[arg(long = "id")]
    pub(crate) ids: Vec<String>,

    /// Sample accession; repeat as needed. With --fastq, the sample's name.
    #[arg(long = "sample")]
    pub(crate) samples: Vec<String>,

    /// Keep only these samples; repeat as needed.
    #[arg(long = "include-sample")]
    pub(crate) include_samples: Vec<String>,

    /// Leave out these samples; repeat as needed.
    #[arg(long = "exclude-sample")]
    pub(crate) exclude_samples: Vec<String>,

    /// Keep runs matching `field=value` or `field!=value`.
    #[arg(long = "where")]
    pub(crate) where_predicates: Vec<String>,

    /// Leave out runs matching `field=value` or `field!=value`.
    #[arg(long = "exclude-where")]
    pub(crate) exclude_where_predicates: Vec<String>,

    /// Table with sample metadata, such as condition and batch.
    #[arg(long = "metadata")]
    pub(crate) metadata: Vec<PathBuf>,

    /// Add a run from FASTQ files on this computer: one file, or both mates.
    /// The files are used where they are. Needs --run; --sample names its sample.
    #[arg(long, num_args = 1..=2, value_names = ["R1", "R2"], requires = "run",
        conflicts_with_all = ["ids", "fastq_table"])]
    pub(crate) fastq: Vec<PathBuf>,

    /// Name of the run given with --fastq.
    #[arg(long, requires = "fastq")]
    pub(crate) run: Option<String>,

    /// Add many runs from a table with the columns run, sample, fastq_1 and
    /// fastq_2. Other columns become metadata.
    #[arg(long, value_name = "TABLE")]
    pub(crate) fastq_table: Vec<PathBuf>,

    /// Copy the files of --fastq and --fastq-table into the project.
    #[arg(long)]
    pub(crate) copy: bool,

    /// Which value wins when your table and the archive differ.
    #[arg(long, value_enum, default_value = "prefer_local")]
    pub(crate) merge_strategy: MetadataMergeStrategy,
}

#[derive(Args, Debug)]
pub(crate) struct ResolveArgs {
    /// Has no effect: every `resolve` looks up the accessions again.
    #[arg(long)]
    pub(crate) force: bool,
    /// What to do when a source value and your edit both changed.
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
    /// Only this kind of result.
    #[arg(long, value_enum)]
    pub(crate) group: Option<OutputGroup>,
    /// Only this subject, such as a run accession.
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
        /// What to do when a source value and your edit both changed.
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
    /// Download or import a reference and build its index.
    Prepare(RefsPrepareArgs),
    /// Copy the prepared reference into a new directory for other projects.
    Export {
        /// New or empty directory.
        directory: PathBuf,
    },
    /// Use a reference from `rnaa refs export`, without network or index building.
    Import {
        /// Directory written by `rnaa refs export`.
        directory: PathBuf,
    },
}

#[derive(Args, Debug)]
pub(crate) struct RefsPrepareArgs {
    /// Preset organism: human or mouse.
    #[arg(long)]
    pub(crate) organism: Option<String>,
    /// Reference release, or `latest`.
    #[arg(long)]
    pub(crate) ensembl: Option<String>,
    /// Your own GTF annotation; use with --cdna.
    #[arg(long)]
    pub(crate) gtf: Option<PathBuf>,
    /// Your own transcript FASTA; use with --gtf.
    #[arg(long)]
    pub(crate) cdna: Option<PathBuf>,
    /// Keep transcripts on patches and alternate haplotypes in a preset.
    #[arg(long)]
    pub(crate) include_alt: bool,
}

#[derive(Args, Debug)]
pub(crate) struct DownloadArgs {
    #[command(flatten)]
    pub(crate) options: DownloadOptions,

    /// Keep running and wait for new work.
    #[arg(long)]
    pub(crate) forever: bool,
}

#[derive(Args, Debug)]
#[command(next_help_heading = "Download")]
pub(crate) struct DownloadOptions {
    /// Runs downloaded at the same time (default 2).
    #[arg(long)]
    pub(crate) concurrency: Option<usize>,
    /// Connections for each large file, 1 to 64 (default 8).
    #[arg(long)]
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
    /// What to record about mapped and dropped reads (default compact).
    #[arg(long, value_enum)]
    pub(crate) read_summary: Option<rnaa_storage::config::ReadSummaryDetail>,
    /// What to do with a run whose declared layout does not fit its reads: refuse it (default),
    /// use the layout that the reads show, or also pair joined mates by their order.
    #[arg(long, value_enum)]
    pub(crate) layout_mismatch: Option<rnaa_storage::config::LayoutPolicy>,
    /// CPU threads for trimming and quantification together; 0 is automatic (default).
    #[arg(long)]
    pub(crate) worker_budget: Option<usize>,
    /// Exact-match cache allowance across mapping threads of each run, MiB (default 64).
    #[arg(long)]
    pub(crate) match_cache_mb: Option<usize>,
    /// FASTQ files to keep after quantification (default both).
    #[arg(long, value_enum, help_heading = "Disk space")]
    pub(crate) fastq_retention: Option<FastqRetention>,
    /// Trimming threads per run, at most 16 (default 3).
    #[arg(long)]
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
    /// Mapping threads per run (default 2).
    #[arg(long)]
    pub(crate) threads: Option<usize>,
    /// Runs quantified at the same time; derived from the CPU budget by default.
    #[arg(long)]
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
    #[command(flatten)]
    pub(crate) overrides: QuantOverrides,
}

#[derive(Args, Debug)]
pub(crate) struct Deseq2Args {
    /// Check the design and the contrasts against the counted runs, and change nothing.
    #[arg(long, default_value_t = false)]
    pub(crate) dry_run: bool,
    /// Target significance level for independent filtering (default 0.10).
    #[arg(long)]
    pub(crate) independent_filter_alpha: Option<f64>,
    /// Non-negative log2 fold-change threshold for the Wald test.
    #[arg(long, allow_negative_numbers = true)]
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
    /// Design formula, such as `~ batch + condition`.
    #[arg(long)]
    pub(crate) design: Option<String>,
    /// Factor, level and reference level, such as
    /// `condition treated control`; repeat as needed.
    #[arg(long = "contrast", num_args = 3, value_names = ["FACTOR", "LEVEL", "REFERENCE"])]
    pub(crate) contrast: Vec<String>,
}

#[derive(Args, Debug)]
pub(crate) struct NormalizeArgs {
    /// Design formula, such as `~ batch + condition`.
    #[arg(long)]
    pub(crate) design: Option<String>,
}

#[derive(Args, Debug)]
pub(crate) struct CorrArgs {
    /// Expression matrix to use instead of the project's VST values.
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
    /// Correlation method: pearson, spearman, kendall, bicor, hellcor,
    /// gaussian-rank, dcor or xi.
    #[arg(long)]
    pub(crate) method: Option<ParsedSpec<CorrelationMethod>>,
    /// Select genes: all, topvar:N, mean_gt:X, genes:PATH, regex:PATTERN, or biotype:TYPE
    #[arg(long)]
    pub(crate) geneset: Option<ParsedSpec<GeneSet>>,
    /// Output: dense, edges:topk=N or edges:threshold=R.
    #[arg(long = "out")]
    pub(crate) out_spec: Option<ParsedSpec<OutputMode>>,
    /// Detect modules and test them against the gene sets in this GMT file.
    #[arg(long = "module-gmt")]
    pub(crate) module_gmt: Option<PathBuf>,
    /// Genes reported per module; the module itself keeps all its genes.
    #[arg(long = "module-top", default_value_t = 500, requires = "module_gmt")]
    pub(crate) module_top: usize,
    /// Smallest module to report.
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
    /// Random gene sets for the first stage of pathway enrichment.
    #[arg(
        long = "fgsea-permutations",
        default_value_t = 1000,
        requires = "module_gmt"
    )]
    pub(crate) fgsea_permutations: usize,
    /// Use only these permutations, as in RNAA before 0.7.1. P-values cannot
    /// fall below about 1 / permutations [default: multilevel method].
    #[arg(long = "fgsea-simple", requires = "module_gmt")]
    pub(crate) fgsea_simple: bool,
    /// Random seed for pathway enrichment.
    #[arg(long = "fgsea-seed", default_value_t = 42, requires = "module_gmt")]
    pub(crate) fgsea_seed: u64,
    /// Smallest gene set to test.
    #[arg(long = "fgsea-min-size", default_value_t = 10, requires = "module_gmt")]
    pub(crate) fgsea_min_size: usize,
    /// Largest gene set to test.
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
    /// Decide again which runs pass, using the limits in rnaa.toml.
    Reevaluate(QcReevaluateArgs),
}

#[derive(Args, Debug)]
pub(crate) struct QcReevaluateArgs {}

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
    /// Write one directory per counted run into DIR instead: abundance.h5, gene
    /// and unique counts, run_info.json and the manifests, with fixed names.
    #[arg(long, value_name = "DIR", conflicts_with_all = ["format", "what", "require_current_cohort", "require_current_admission", "require_current_design", "require_current"])]
    pub(crate) per_run: Option<PathBuf>,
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
    /// Metadata column to group samples by.
    #[arg(long)]
    pub(crate) stratify: Option<String>,
    #[command(flatten)]
    pub(crate) validation: ExportValidationArgs,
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

#[cfg(test)]
mod tests {
    use super::Cli;
    use clap::CommandFactory;

    fn undocumented(command: &clap::Command, path: &str, missing: &mut Vec<String>) {
        for argument in command.get_arguments() {
            if argument.get_help().is_none() {
                missing.push(format!("{path} {}", argument.get_id()));
            }
        }
        for child in command.get_subcommands() {
            let path = format!("{path} {}", child.get_name());
            if child.get_about().is_none() {
                missing.push(path.clone());
            }
            undocumented(child, &path, missing);
        }
    }

    #[test]
    fn every_command_and_option_has_help() {
        let mut missing = Vec::new();
        undocumented(&Cli::command(), "rnaa", &mut missing);
        assert!(missing.is_empty(), "no help text: {missing:#?}");
    }
}
