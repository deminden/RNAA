//! CLI arguments and conversion into typed workflow settings.
mod analysis;
mod export;
mod ingest;
mod queue;
mod storage;
pub(crate) use analysis::*;
use anyhow::{Result, bail};
use clap::{Args, Parser, Subcommand};
pub(crate) use export::*;
pub(crate) use ingest::*;
pub(crate) use queue::{QueueArgs, QueueCommand, QueueWorkArgs, Within};
use rnaa_storage::config::{
    Adjustment, CleanupMode, CleanupWhen, DownloadPreference, FastqRetention,
    MetadataMergeStrategy, ParsedSpec,
};
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::model::{ContrastSpec, CorrelationMethod, GeneSet, OutputMode};
use rnaa_storage::samplesheet::publication::ConflictPolicy;
use std::path::PathBuf;
pub(crate) use storage::{
    FileStorageCommand, GcArgs, GenerationStorageCommand, JobsArgs, JobsCommand, StorageArgs,
    StorageCommand, UnpublishedStorageCommand,
};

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

    /// Try for this many seconds while a command on another computer has the project, and
    /// then end with an error. Without it, RNAA waits only until it is clear whether that
    /// command still works, for at most 120 seconds.
    #[arg(
        long,
        global = true,
        value_name = "SECONDS",
        help_heading = "Global options"
    )]
    pub(crate) wait: Option<u64>,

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
            Self::Runs(_) => "runs",
            Self::Storage(_) => "storage",
            Self::Jobs(_) => "jobs",
            Self::Doctor { .. } => "doctor",
            Self::Export(_) => "export",
            Self::Queue(_) => "queue",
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
    Quant(QuantCommand),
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
    /// List the runs that are not counted yet, with state, attempts and last error.
    ///
    /// The run that has not moved for longest comes first.
    Runs(RunsArgs),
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
    /// Count the runs of a project with many batch jobs on a cluster.
    Queue(QueueArgs),
    /// Export the results as one bundle, optionally by a metadata column.
    Survey(SurveyArgs),
    /// Write a Markdown summary of an export (default: the newest one).
    Report(ReportArgs),
}

#[derive(Args, Debug)]
pub(crate) struct InitArgs {
    /// Start from this configuration file.
    #[arg(long)]
    pub(crate) config: Option<PathBuf>,
    /// Create the project although its directory is on a network or cluster filesystem and
    /// `storage.catalog_dir = "project"` keeps the catalog there, where it can be damaged.
    #[arg(long, default_value_t = false)]
    pub(crate) allow_network_filesystem: bool,
}

#[derive(Args, Debug)]
pub(crate) struct RunsArgs {
    /// Only runs in these states, such as DOWNLOADING or QUANT_FAILED.
    #[arg(long = "state", value_name = "STATE", value_delimiter = ',', value_parser = parse_state)]
    pub(crate) states: Vec<rnaa_storage::RunState>,
    /// Also list the counted runs.
    #[arg(long, conflicts_with = "states")]
    pub(crate) all: bool,
    /// Print a list for programs.
    #[arg(long)]
    pub(crate) json: bool,
}

fn parse_state(text: &str) -> Result<rnaa_storage::RunState, String> {
    text.to_ascii_uppercase().parse().map_err(|_| {
        let known = rnaa_storage::RunState::ALL.map(rnaa_storage::RunState::as_str);
        format!("the states are {}", known.join(", "))
    })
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

    /// Forget an --exclude-run, so that the run can come back.
    #[arg(long = "exclude-run", value_name = "RUN")]
    pub(crate) exclude_runs: Vec<String>,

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

    /// Leave out this run, such as SRR1234567; repeat as needed.
    #[arg(long = "exclude-run", value_name = "RUN")]
    pub(crate) exclude_runs: Vec<String>,

    /// Leave out these samples, by sample accession; repeat as needed.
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

    /// Add filters that match no run of the project, too.
    #[arg(long)]
    pub(crate) force: bool,

    /// Copy the files of --fastq and --fastq-table into the project.
    #[arg(long)]
    pub(crate) copy: bool,

    /// Which value wins when your table and the archive differ.
    #[arg(long, value_enum, default_value = "prefer_local")]
    pub(crate) merge_strategy: MetadataMergeStrategy,
}

#[derive(Args, Debug)]
pub(crate) struct ResolveArgs {
    /// Ask the archives again about runs that are known already.
    #[arg(long)]
    pub(crate) force: bool,
    /// What to do when a source value and your edit both changed.
    #[arg(long, value_enum, default_value = "fail")]
    pub(crate) metadata_conflicts: ConflictPolicy,
    /// Take the runs from this file of another project instead of asking the archive.
    #[arg(long, hide = true, value_name = "FILE")]
    pub(crate) known: Option<PathBuf>,
    /// Set by `run`, which is often started again and also keeps the runs of a study.
    #[arg(skip)]
    pub(crate) by_run: bool,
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
    /// Use the reference of another project or from `rnaa refs export`, without network
    /// or index building.
    Import {
        /// The other project, or a directory written by `rnaa refs export`.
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
    /// Show the biological samples that miss the limits under [qc] in rnaa.toml, and why.
    ///
    /// The reads of all runs of a sample count together, unless `qc.each_run` is true.
    Samples {
        /// Show those that pass too.
        #[arg(long)]
        all: bool,
        /// Emit a machine-readable report.
        #[arg(long)]
        json: bool,
    },
}

#[derive(Args, Debug)]
pub(crate) struct QcReevaluateArgs {}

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
