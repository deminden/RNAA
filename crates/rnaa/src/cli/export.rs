//! Arguments of the commands that write results for people and other programs.
use super::*;

#[derive(Clone, Copy, Debug, clap::ValueEnum, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum ExportFormat {
    /// Text with tabs.
    Tsv,
    /// Text with commas.
    Csv,
    /// AnnData, with --what counts, normalized or vst.
    H5ad,
}

#[derive(Args, Debug)]
pub(crate) struct ExportArgs {
    /// File format of the tables.
    #[arg(long, value_enum, default_value = "tsv")]
    pub(crate) format: ExportFormat,
    /// Which results to write.
    #[arg(long, value_enum, default_value = "all")]
    pub(crate) what: crate::export::Selection,
    /// Write one directory per counted run into DIR instead: abundance.h5, gene
    /// and unique counts, run_info.json and the manifests, with fixed names.
    #[arg(long, value_name = "DIR", conflicts_with_all = ["format", "what", "require_current_cohort", "require_current_admission", "require_current_design", "require_current"])]
    pub(crate) per_run: Option<PathBuf>,
    /// Write the read classes of all counted runs into DIR, one file per study. kallistors
    /// quantifies from them, and RNAA draws bootstrap samples from the same data.
    #[arg(long, value_name = "DIR", conflicts_with_all = ["per_run", "format", "what", "require_current_cohort", "require_current_admission", "require_current_design", "require_current"])]
    pub(crate) classes: Option<PathBuf>,
    /// Write bootstraps.h5, which sleuth and tximport read, for runs from --per-run or
    /// `rnaa queue`, with samples from their read classes. Needs no project.
    #[arg(long, value_name = "RUN_DIR", num_args = 1.., conflicts_with_all = ["per_run", "classes", "format", "what", "require_current_cohort", "require_current_admission", "require_current_design", "require_current"])]
    pub(crate) kallisto: Vec<PathBuf>,
    /// Write bootstrap samples into DIR, one compact matrix for each biological sample, with
    /// the runs of a sample added up. A column is one estimate of all transcripts together.
    #[arg(long, value_name = "DIR", conflicts_with_all = ["kallisto", "per_run", "classes", "format", "what", "require_current_cohort", "require_current_admission", "require_current_design", "require_current"])]
    pub(crate) draws: Option<PathBuf>,
    /// Take the runs for --draws from directories of --per-run or `rnaa queue`. Needs no
    /// project.
    #[arg(long, value_name = "RUN_DIR", num_args = 1.., requires = "draws")]
    pub(crate) runs: Vec<PathBuf>,
    /// Table with the columns run and sample for --runs. Otherwise each run is a sample.
    #[arg(long, value_name = "TSV", requires = "runs")]
    pub(crate) samples: Option<PathBuf>,
    /// Write only part I of N of the samples, so that N jobs share the work. The last command,
    /// without this option, checks all files and writes the index.
    #[arg(long, value_name = "I/N", requires = "runs", value_parser = crate::export::parse_shard)]
    pub(crate) shard: Option<(usize, usize)>,
    /// With --draws: for samples with several runs, also write the effective lengths, counts
    /// and draws of each run to SAMPLE.runs.h5.
    #[arg(long, requires = "draws")]
    pub(crate) per_run_values: bool,
    /// With --draws: also keep the spread of each run's samples in DIR, for the numbers that
    /// `rnaa deseq2 --bootstrap-cache DIR` asks for, which then draws nothing.
    #[arg(long, value_name = "DIR", requires = "draws")]
    pub(crate) bootstrap_cache: Option<PathBuf>,
    /// Number of bootstrap samples for --draws and --kallisto.
    #[arg(long, value_name = "N", default_value_t = 50)]
    pub(crate) bootstraps: u32,
    #[command(flatten)]
    pub(crate) validation: ExportValidationArgs,
}

impl ExportArgs {
    /// Whether it works on directories only.
    pub(crate) fn needs_project(&self) -> bool {
        self.kallisto.is_empty() && self.runs.is_empty()
    }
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
