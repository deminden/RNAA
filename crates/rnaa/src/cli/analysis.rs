//! Arguments of the commands that analyse counts.
use super::*;

#[derive(Args, Debug)]
pub(crate) struct Deseq2Args {
    /// Check the design and the contrasts against the counted runs, and change nothing.
    #[arg(long, default_value_t = false)]
    pub(crate) dry_run: bool,
    /// Take bootstrap samples from this directory if they are there, and keep new ones in it.
    /// Then no run is drawn twice, also after a failure and in another project.
    #[arg(long, value_name = "DIR", conflicts_with = "genes_only")]
    pub(crate) bootstrap_cache: Option<PathBuf>,
    /// Keep outliers in groups of seven samples or more. By default their counts are replaced
    /// and the gene or isoform is fitted again, as DESeq2 does.
    #[arg(long, default_value_t = false)]
    pub(crate) no_outlier_replacement: bool,
    /// Leave out the tests of isoforms, which are made by default beside those of genes.
    #[arg(long, default_value_t = false)]
    pub(crate) genes_only: bool,
    /// Also adjust each isoform for the choice of its gene, for selecting genes first
    /// and isoforms within them. Adds two columns to the isoform tables.
    #[arg(long, default_value_t = false, conflicts_with = "genes_only")]
    pub(crate) stagewise: bool,
    /// How gene counts are made from transcripts (default lengthScaledTPM); `raw` for
    /// assays whose reads mark one end of a transcript, such as CAGE or QuantSeq.
    #[arg(long, value_enum, value_name = "MODE")]
    pub(crate) counts_from_abundance: Option<rnaa_storage::config::CountMode>,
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
