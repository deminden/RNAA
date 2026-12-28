use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use crate::model::{CorrelationMethod, GeneSet, OutputMode};
use anyhow::{Context, Result};
use rnaa_analysis::design::{CorrelationModelLimits, Purpose};
use serde::{Deserialize, Serialize};
mod edit;
mod extract;
mod options;
pub use edit::save_refs;
pub use extract::{ExtractionConfig, IncompleteSpots, LayoutPolicy};
pub use options::{Adjustment, LfcAlternative, LfcShrinkage, ParsedSpec, Transform, WaldThreshold};
pub use rnaa_analysis::tximport::CountMode;

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectConfig {
    pub project: ProjectSection,
    #[serde(default)]
    pub resolver: ResolverConfig,
    #[serde(default)]
    pub download: DownloadConfig,
    #[serde(default)]
    pub extract: ExtractionConfig,
    #[serde(default)]
    pub refs: RefsConfig,
    #[serde(default)]
    pub storage: StorageConfig,
    #[serde(default)]
    pub resources: crate::resources::ResourceConfig,
    #[serde(default)]
    pub quant: QuantConfig,
    #[serde(default)]
    pub metadata: crate::metadata::MetadataConfig,
    #[serde(default)]
    pub deseq2: Deseq2Config,
    #[serde(default)]
    pub corr: CorrConfig,
}

impl ProjectConfig {
    /// Validate every section. Failures carry [`crate::error::Condition::InvalidConfiguration`].
    pub fn validate(&self) -> Result<()> {
        self.validate_sections().map_err(|error| {
            crate::error::tag(error, crate::error::Condition::InvalidConfiguration)
        })
    }

    fn validate_sections(&self) -> Result<()> {
        if self.project.schema_version != 1 {
            anyhow::bail!(
                "unsupported project configuration schema_version {}; expected 1",
                self.project.schema_version
            );
        }
        self.resolver.validate()?;
        self.download.validate()?;
        self.refs.validate()?;
        self.quant.validate()?;
        self.extract.validate()?;
        self.resources.validate()?;
        self.storage.active_size_limit()?;
        self.deseq2.validate()?;
        self.corr.validate()?;
        self.metadata.validate()?;
        Ok(())
    }

    pub fn load(path: &Path) -> Result<Self> {
        let content = fs::read_to_string(path)
            .with_context(|| format!("failed to read config at {}", path.display()))?;
        Self::parse(&content, path)
    }

    /// Reload an inspected configuration without reading past its admitted size.
    pub fn load_checked(path: &Path, bytes: u64, fence: &crate::Fence<'_>) -> Result<Self> {
        use std::io::Read;
        let mut input = crate::manifest::VerifiedArtifactReader::capture_checked(
            "CONFIG",
            path,
            Some(bytes),
            fence,
        )?;
        let mut content = String::new();
        input.read_to_string(&mut content)?;
        input.finish()?;
        fence.poll()?;
        let config = Self::parse(&content, path)?;
        fence.poll()?;
        Ok(config)
    }

    fn parse(content: &str, path: &Path) -> Result<Self> {
        let config: Self = toml::from_str(content)
            .with_context(|| format!("failed to parse TOML config {}", path.display()))
            .map_err(|error| {
                crate::error::tag(error, crate::error::Condition::InvalidConfiguration)
            })?;
        config.validate()?;
        Ok(config)
    }

    /// Write generated configuration for a fixture or an owned project setup.
    /// Commands use [`Self::create_file`] when initializing a user project.
    pub fn save(&self, path: &Path) -> Result<()> {
        fs::write(path, self.to_toml()?)
            .with_context(|| format!("failed to write config at {}", path.display()))
    }

    /// Publish a complete configuration only while the destination is absent.
    pub fn create_file(&self, path: &Path) -> Result<()> {
        let content = self.to_toml()?;
        let parent = path.parent().filter(|path| !path.as_os_str().is_empty());
        let parent = parent.unwrap_or_else(|| Path::new("."));
        let mut builder = tempfile::Builder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            builder.permissions(fs::Permissions::from_mode(0o666));
        }
        let mut staged = builder.prefix(".rnaa-config-").tempfile_in(parent)?;
        staged.write_all(content.as_bytes())?;
        staged.as_file().sync_all()?;
        staged
            .persist_noclobber(path)
            .with_context(|| format!("failed to create config at {}", path.display()))?;
        #[cfg(unix)]
        fs::File::open(parent)?.sync_all()?;
        Ok(())
    }

    fn to_toml(&self) -> Result<String> {
        self.validate()?;
        toml::to_string_pretty(self).context("failed to serialize config")
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectSection {
    pub name: String,
    pub schema_version: u32,
}

impl Default for ProjectSection {
    fn default() -> Self {
        Self {
            name: "rnaa-project".to_string(),
            schema_version: 1,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ResolverConfig {
    pub fields: Vec<String>,
    pub merge_strategy: MetadataMergeStrategy,
}

impl ResolverConfig {
    fn validate(&self) -> Result<()> {
        let mut fields = std::collections::BTreeSet::new();
        for field in &self.fields {
            if field.is_empty()
                || !field
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
                || !fields.insert(field.as_str())
            {
                anyhow::bail!("resolver.fields must contain distinct field names, got {field:?}");
            }
        }
        if !fields.contains("run_accession")
            || !(fields.contains("study_accession") || fields.contains("secondary_study_accession"))
        {
            anyhow::bail!(
                "resolver.fields must include run_accession and at least one study accession field"
            );
        }
        Ok(())
    }
}

impl Default for ResolverConfig {
    fn default() -> Self {
        Self {
            fields: default_resolver_fields(),
            merge_strategy: MetadataMergeStrategy::PreferLocal,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DownloadConfig {
    pub concurrency: usize,
    /// Connections for one large file.
    pub parts: usize,
    pub retries: u32,
    pub backoff_seconds: Vec<u64>,
    pub prefer: DownloadPreference,
    /// Use the other source if the preferred one lacks or refuses a run.
    pub fallback: bool,
    pub order: RunOrder,
    pub connect_timeout_seconds: u64,
    pub read_timeout_seconds: u64,
    pub max_transfer_seconds: u64,
}

impl Default for DownloadConfig {
    fn default() -> Self {
        const TIMEOUT_SECONDS: u64 = 30;
        Self {
            concurrency: 2,
            parts: 8,
            retries: 6,
            backoff_seconds: vec![1, 2, 4, 8, 16, 32],
            prefer: DownloadPreference::Fastq,
            fallback: true,
            order: RunOrder::Largest,
            connect_timeout_seconds: TIMEOUT_SECONDS,
            read_timeout_seconds: TIMEOUT_SECONDS,
            max_transfer_seconds: 86_400,
        }
    }
}

impl DownloadConfig {
    pub fn validate(&self) -> anyhow::Result<()> {
        if !(1..=64).contains(&self.parts) {
            anyhow::bail!("download.parts must be between 1 and 64");
        }
        if self.concurrency == 0
            || self.connect_timeout_seconds == 0
            || self.read_timeout_seconds == 0
            || self.max_transfer_seconds == 0
        {
            anyhow::bail!(
                "download concurrency and connect/read/transfer timeouts must be positive"
            );
        }
        Instant::now()
            .checked_add(Duration::from_secs(self.max_transfer_seconds))
            .context("download.max_transfer_seconds does not fit a transfer deadline")?;
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RefsConfig {
    pub organism: String,
    pub ensembl: String,
    pub custom_gtf: String,
    pub custom_cdna: String,
    /// Include patches and alternate haplotypes in a preset reference.
    pub include_alt: bool,
    pub index_k: usize,
    /// Zero uses the reference build's admitted CPU budget.
    pub index_threads: usize,
    pub max_source_line_mb: u64,
    pub max_decoded_mb: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum GencodeOrganism {
    Human,
    Mouse,
}

impl RefsConfig {
    pub fn validate(&self) -> anyhow::Result<()> {
        if self.custom_cdna.is_empty() != self.custom_gtf.is_empty() {
            anyhow::bail!("custom references require both refs.custom_cdna and refs.custom_gtf");
        }
        if self.custom_cdna.is_empty() {
            self.gencode_source()?;
        } else {
            validate_path(Path::new(&self.custom_cdna), "refs.custom_cdna")?;
            validate_path(Path::new(&self.custom_gtf), "refs.custom_gtf")?;
        }
        self.max_source_line_mb
            .checked_mul(1024 * 1024)
            .filter(|n| *n > 0 && isize::try_from(*n).is_ok())
            .ok_or_else(|| {
                anyhow::anyhow!("refs.max_source_line_mb must be positive and addressable")
            })?;
        self.max_decoded_mb
            .checked_mul(1024 * 1024)
            .ok_or_else(|| anyhow::anyhow!("refs.max_decoded_mb overflows byte accounting"))?;
        if !(5..=31).contains(&self.index_k) || self.index_k.is_multiple_of(2) {
            anyhow::bail!("reference index_k must be odd and between 5 and 31");
        }
        Ok(())
    }

    /// Resolve a configured preset and release without querying the provider.
    pub fn gencode_source(&self) -> Result<(GencodeOrganism, Option<String>)> {
        let organism = match self.organism.as_str() {
            "human" => GencodeOrganism::Human,
            "mouse" => GencodeOrganism::Mouse,
            other => anyhow::bail!("unsupported organism preset {other}"),
        };
        let release = self.ensembl.trim();
        if release.eq_ignore_ascii_case("latest") {
            return Ok((organism, None));
        }
        let number = release.trim_start_matches('v');
        let (prefix, number) = match organism {
            GencodeOrganism::Human => ('v', number),
            GencodeOrganism::Mouse => ('M', number.trim_start_matches('M')),
        };
        if !number.bytes().all(|byte| byte.is_ascii_digit())
            || !number.parse::<u32>().is_ok_and(|value| value > 0)
        {
            anyhow::bail!("invalid GENCODE reference release {release}");
        }
        Ok((organism, Some(format!("{prefix}{number}"))))
    }
}

impl Default for RefsConfig {
    fn default() -> Self {
        Self {
            index_k: 31,
            index_threads: 0,
            max_source_line_mb: 1,
            max_decoded_mb: 0,
            organism: "human".into(),
            ensembl: "latest".into(),
            custom_gtf: String::new(),
            custom_cdna: String::new(),
            include_alt: false,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default, deny_unknown_fields)]
pub struct StorageConfig {
    pub shared_root: String,
    pub max_active_size: String,
}

impl StorageConfig {
    pub fn active_size_limit(&self) -> Result<Option<u64>> {
        let limit = self.max_active_size.trim();
        if limit.is_empty() {
            Ok(None)
        } else {
            crate::util::parse_size_bytes(limit)
                .map(Some)
                .context("invalid storage.max_active_size")
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct QuantConfig {
    pub strand: QuantStrand,
    /// Also count the fragments that belong to a single gene, by orientation.
    pub unique_counts: bool,
    /// What to record about where the reads of a run went.
    pub read_summary: ReadSummaryDetail,
    pub single_fragment_length: f64,
    pub single_fragment_sd: f64,
    pub worker_budget: usize,
    pub threads: usize,
    /// Aggregate exact-match lookup cache across mapping threads for one run, MiB.
    pub match_cache_mb: usize,
    pub fastq_max_line_mb: usize,
    pub fastq_max_decoded_mb: usize,
    pub workers: usize,
    pub preprocess: bool,
    pub fastq_retention: FastqRetention,
    pub preprocess_threads: usize,
    pub qc_gate: PreprocessQcGate,
    pub preprocess_strict: bool,
    pub preprocess_max_input_mb: usize,
    pub cleanup: CleanupMode,
    pub trash_days: u64,
    pub cleanup_on: CleanupWhen,
}

impl Default for QuantConfig {
    fn default() -> Self {
        Self {
            strand: QuantStrand::Unstranded,
            unique_counts: false,
            read_summary: ReadSummaryDetail::Compact,
            single_fragment_length: 200.0,
            single_fragment_sd: 20.0,
            worker_budget: 0,
            threads: 2,
            match_cache_mb: 64,
            fastq_max_line_mb: 1,
            fastq_max_decoded_mb: 0,
            workers: 0,
            preprocess: false,
            fastq_retention: FastqRetention::Both,
            // Trimming one run scales little beyond this, so more runs in
            // parallel use the CPUs better.
            preprocess_threads: 3,
            qc_gate: PreprocessQcGate::default(),
            preprocess_strict: true,
            preprocess_max_input_mb: 0,
            cleanup: CleanupMode::None,
            trash_days: 7,
            cleanup_on: CleanupWhen::Success,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Deseq2Config {
    pub design: String,
    pub counts_from_abundance: CountMode,
    /// Target significance level for DESeq2 independent filtering.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub independent_filter_alpha: Option<f64>,
    /// Optional test of a minimum or maximum log2 fold change.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wald_threshold: Option<WaldThreshold>,
    /// Optional effect-size shrinkage applied after inference.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lfc_shrinkage: Option<LfcShrinkage>,
    /// A reduced formula requests a likelihood-ratio test for differential expression.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reduced_design: Option<String>,
}

impl Deseq2Config {
    pub const DEFAULT_FILTER_ALPHA: f64 = 0.1;

    pub fn filter_alpha(&self) -> f64 {
        self.independent_filter_alpha
            .unwrap_or(Self::DEFAULT_FILTER_ALPHA)
    }

    pub fn non_default_filter_alpha(&self) -> Option<f64> {
        let alpha = self.filter_alpha();
        (alpha != Self::DEFAULT_FILTER_ALPHA).then_some(alpha)
    }

    pub fn reduced_design_for(&self, stage: &str) -> Option<&str> {
        (stage == "deseq2")
            .then_some(self.reduced_design.as_deref())
            .flatten()
    }

    /// Reject settings the DE stage would reject, before any computation.
    pub fn validate(&self) -> Result<()> {
        Purpose::DifferentialExpression
            .validate_formula(&self.design)
            .context("invalid deseq2.design")?;
        let alpha = self.filter_alpha();
        if !(0.0 < alpha && alpha < 1.0) {
            anyhow::bail!("deseq2.independent_filter_alpha must be strictly between 0 and 1");
        }
        if let Some(threshold) = self.wald_threshold
            && (!threshold.log2_fold_change.is_finite() || threshold.log2_fold_change < 0.0)
        {
            anyhow::bail!("deseq2.wald_threshold.log2_fold_change must be finite and non-negative");
        }
        if let Some(reduced) = &self.reduced_design {
            Purpose::DifferentialExpression
                .validate_formula(reduced)
                .context("invalid deseq2.reduced_design")?;
            if self.wald_threshold.is_some() {
                anyhow::bail!("a likelihood-ratio test cannot use a Wald fold-change threshold");
            }
        }
        Ok(())
    }
}

impl Default for Deseq2Config {
    fn default() -> Self {
        Self {
            design: default_design(),
            counts_from_abundance: CountMode::default(),
            independent_filter_alpha: None,
            wald_threshold: None,
            lfc_shrinkage: None,
            reduced_design: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CorrConfig {
    pub block_rows: usize,
    pub max_memory_mb: usize,
    pub max_output_mb: usize,
    /// `residualize` removes the nuisance model's effects from each gene
    /// before correlating; `none` correlates the matrix as is.
    pub adjust: Adjustment,
    /// Correlation nuisance model, independent of `deseq2.design`. The default
    /// `~ batch + condition` removes the condition effect too, so group mean
    /// differences cannot manufacture co-expression (owner decision 5).
    pub model: String,
    pub method: ParsedSpec<CorrelationMethod>,
    pub geneset: ParsedSpec<GeneSet>,
    pub output: ParsedSpec<OutputMode>,
    pub threads: usize,
    /// External correlation matrix. An absent value selects the current DE matrix.
    pub matrix: Option<PathBuf>,
    /// Pathway and module settings. An absent value disables module enrichment.
    pub modules: Option<CorrModuleConfig>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CorrModuleConfig {
    pub gmt_path: PathBuf,
    pub top_genes: usize,
    pub min_module_size: usize,
    /// Neighbours per gene in the mutual k-nearest-neighbour graph.
    pub neighbors: usize,
    pub permutations: usize,
    pub seed: u64,
    pub pathway_min_size: usize,
    pub pathway_max_size: Option<usize>,
    /// Detect modules as Louvain communities of the shared-nearest-neighbour
    /// graph at this resolution instead of connected components.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub community_resolution: Option<Resolution>,
    /// Test pathways with permutations only instead of fgsea's multilevel
    /// method. The p-values then cannot fall below about 1 / permutations.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub simple_permutations: bool,
}

impl CorrModuleConfig {
    pub fn validate(&self) -> Result<()> {
        validate_path(&self.gmt_path, "corr.modules.gmt_path")?;
        if self.top_genes == 0 || self.min_module_size < 2 {
            anyhow::bail!("module-top must be positive and module-min-size must be at least 2");
        }
        if self.neighbors == 0 {
            anyhow::bail!("module-neighbors must be positive");
        }
        if self
            .community_resolution
            .is_some_and(|resolution| !(resolution.0.is_finite() && resolution.0 > 0.0))
        {
            anyhow::bail!("module-communities resolution must be a positive finite number");
        }
        if self.permutations < 100 {
            anyhow::bail!(
                "fgsea-permutations must be at least 100; values are not silently increased"
            );
        }
        if self.pathway_min_size == 0
            || self
                .pathway_max_size
                .is_some_and(|max| max < self.pathway_min_size)
        {
            anyhow::bail!("fgsea pathway sizes must be positive with max-size >= min-size");
        }
        Ok(())
    }
}

/// A community-detection resolution, compared by its bits.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Resolution(pub f64);
impl PartialEq for Resolution {
    fn eq(&self, other: &Self) -> bool {
        self.0.to_bits() == other.0.to_bits()
    }
}
impl Eq for Resolution {}

impl Default for CorrConfig {
    fn default() -> Self {
        Self {
            // The blocked-product benchmark selected 256-row tiles.
            block_rows: 256,
            max_memory_mb: 1024,
            max_output_mb: 65536,
            adjust: Adjustment::default(),
            model: default_design(),
            method: "pearson".parse().expect("valid default method"),
            geneset: "topvar:5000".parse().expect("valid default geneset"),
            output: "edges:topk=50".parse().expect("valid default output"),
            threads: 0,
            matrix: None,
            modules: None,
        }
    }
}

impl CorrConfig {
    fn validate(&self) -> Result<()> {
        if !(1..=1024).contains(&self.block_rows)
            || self.max_memory_mb == 0
            || self.max_output_mb == 0
        {
            anyhow::bail!(
                "corr.block_rows must be in 1..=1024 and correlation memory/output limits must be positive"
            );
        }
        CorrelationModelLimits::from_mebibytes(self.max_memory_mb)
            .context("invalid corr.max_memory_mb")?;
        if self.adjust == Adjustment::Residualize {
            Purpose::Correlation
                .validate_formula(&self.model)
                .context("invalid corr.model")?;
        }
        if let Some(path) = &self.matrix {
            validate_path(path, "corr.matrix")?;
        }
        if let GeneSet::Genes(path) = self.geneset.value() {
            validate_path(path, "corr.geneset")?;
        }
        if let Some(modules) = &self.modules {
            modules.validate().context("invalid corr.modules")?;
        }
        Ok(())
    }
}

fn validate_path(path: &Path, setting: &str) -> Result<()> {
    let bytes = path.as_os_str().as_encoded_bytes();
    if bytes.is_empty() || bytes.contains(&0) {
        anyhow::bail!("{setting} must contain a nonempty path without NUL bytes");
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum MetadataMergeStrategy {
    #[value(name = "prefer_remote")]
    PreferRemote,
    #[default]
    #[value(name = "prefer_local")]
    PreferLocal,
    #[serde(rename = "union-with-prefix")]
    UnionWithPrefix,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum DownloadPreference {
    #[default]
    Fastq,
    Sra,
}

/// Which run is downloaded and quantified first.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum RunOrder {
    /// The largest download, so that a large run does not keep a few processors
    /// busy after all others are done.
    #[default]
    Largest,
    /// By accession.
    Accession,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum CleanupMode {
    #[default]
    None,
    Fastq,
    Sra,
    All,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum CleanupWhen {
    #[default]
    Success,
    Always,
    Never,
}

/// How much `run_info.json` tells about the mapped and dropped reads of a run.
/// It has no effect on counts, so changing it does not count runs again.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum ReadSummaryDetail {
    None,
    /// Unmapped, ambiguous and unique fragments, detected genes, and fragment length.
    #[default]
    Compact,
    /// Also the number of transcripts per fragment and the share of the top genes.
    Full,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, Default, PartialEq, Eq, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum FastqRetention {
    #[default]
    Both,
    Original,
    Trimmed,
    None,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreprocessQcGate {
    #[serde(default)]
    pub min_pass_rate: Option<f64>,
    #[serde(default)]
    pub max_low_quality_rate: Option<f64>,
    #[serde(default)]
    pub max_low_complexity_rate: Option<f64>,
    #[serde(default)]
    pub max_too_many_n_rate: Option<f64>,
    #[serde(default)]
    pub max_too_short_rate: Option<f64>,
    #[serde(default)]
    pub max_duplication_rate: Option<f64>,
}

impl Default for PreprocessQcGate {
    fn default() -> Self {
        Self {
            // Conservative fail-fast defaults intended to block catastrophically bad inputs
            // without excluding runs for biologically variable duplication or complexity alone.
            min_pass_rate: Some(0.60),
            max_low_quality_rate: Some(0.30),
            max_low_complexity_rate: None,
            max_too_many_n_rate: Some(0.10),
            max_too_short_rate: Some(0.40),
            max_duplication_rate: None,
        }
    }
}

fn default_resolver_fields() -> Vec<String> {
    [
        "run_accession",
        "study_accession",
        "secondary_study_accession",
        "sample_accession",
        "secondary_sample_accession",
        "experiment_accession",
        "library_layout",
        "instrument_platform",
        "instrument_model",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
        "submitted_ftp",
        "submitted_md5",
        "submitted_bytes",
        "sra_ftp",
        "sra_md5",
        "sra_bytes",
    ]
    .into_iter()
    .map(ToString::to_string)
    .collect()
}

fn default_design() -> String {
    "~ batch + condition".to_string()
}

/// Neighbours per gene in the default module graph.
pub const DEFAULT_MODULE_NEIGHBORS: usize = 20;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum QuantStrand {
    #[default]
    Unstranded,
    Forward,
    Reverse,
    Auto,
}

impl std::str::FromStr for QuantStrand {
    type Err = anyhow::Error;
    fn from_str(value: &str) -> Result<Self> {
        clap::ValueEnum::from_str(value, false)
            .map_err(|_| anyhow::anyhow!("strand must be unstranded, forward, reverse, or auto"))
    }
}
impl QuantConfig {
    /// CPU slots the scheduler may use after leaving the default host reserve.
    pub fn scheduler_cpu_budget(&self, available: usize) -> usize {
        match self.worker_budget {
            0 if available > 4 => available - 2,
            0 => 1,
            requested => requested.min(available).max(1),
        }
    }

    pub fn fastq_max_line_bytes(&self) -> Result<usize> {
        checked_input_mb(self.fastq_max_line_mb, "quant.fastq_max_line_mb", false)
    }
    pub fn fastq_max_decoded_bytes(&self) -> Result<Option<u64>> {
        optional_input_limit(self.fastq_max_decoded_mb, "quant.fastq_max_decoded_mb")
    }
    pub fn preprocess_max_decoded_bytes(&self) -> Result<Option<u64>> {
        let a = self.fastq_max_decoded_bytes()?;
        let b = optional_input_limit(
            self.preprocess_max_input_mb,
            "quant.preprocess_max_input_mb",
        )?;
        Ok(match (a, b) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        })
    }
    pub fn match_cache_bytes(&self) -> Result<u64> {
        let bytes = self
            .match_cache_mb
            .checked_mul(1024 * 1024)
            .filter(|bytes| *bytes > 0 && *bytes <= isize::MAX as usize)
            .context(
                "quant.match_cache_mb must be positive and fit an addressable byte allowance",
            )?;
        Ok(u64::try_from(bytes)?)
    }

    pub fn validate(&self) -> Result<()> {
        self.match_cache_bytes()?;
        self.fastq_max_line_bytes()?;
        self.preprocess_max_decoded_bytes()?;
        crate::util::trash_deadline_ms(crate::util::now_ms()?, self.trash_days)
            .context("invalid quant.trash_days")?;
        if self.threads == 0 || self.preprocess_threads == 0 {
            anyhow::bail!("quant and preprocess threads must be positive");
        }
        for (name, value) in [
            ("single_fragment_length", self.single_fragment_length),
            ("single_fragment_sd", self.single_fragment_sd),
        ] {
            if !value.is_finite() || value <= 0.0 {
                anyhow::bail!("{name} must be finite and positive");
            }
        }
        for threshold in [
            self.qc_gate.min_pass_rate,
            self.qc_gate.max_low_quality_rate,
            self.qc_gate.max_low_complexity_rate,
            self.qc_gate.max_too_many_n_rate,
            self.qc_gate.max_too_short_rate,
            self.qc_gate.max_duplication_rate,
        ]
        .into_iter()
        .flatten()
        {
            if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
                anyhow::bail!("QC thresholds must be finite rates between 0 and 1");
            }
        }
        Ok(())
    }
}

fn checked_input_mb(value: usize, name: &str, allow_zero: bool) -> Result<usize> {
    value
        .checked_mul(1024 * 1024)
        .filter(|bytes| (*bytes > 0 || allow_zero) && *bytes < isize::MAX as usize)
        .with_context(|| {
            format!(
                "{name} must fit an addressable byte limit{}",
                if allow_zero { "" } else { " and be positive" }
            )
        })
}
fn optional_input_limit(value: usize, name: &str) -> Result<Option<u64>> {
    if value == 0 {
        Ok(None)
    } else {
        Ok(Some(u64::try_from(checked_input_mb(value, name, true)?)?))
    }
}

#[cfg(test)]
mod checked_tests;

#[cfg(test)]
mod quant_validation_tests {
    use super::*;
    #[test]
    fn decoded_fastq_limits_are_checked_and_legacy_configs_get_bounded_lines() {
        let mut config = QuantConfig::default();
        assert_eq!(config.fastq_max_line_bytes().unwrap(), 1024 * 1024);
        assert_eq!(config.fastq_max_decoded_bytes().unwrap(), None);
        config.fastq_max_decoded_mb = 2;
        config.preprocess_max_input_mb = 1;
        assert_eq!(
            config.preprocess_max_decoded_bytes().unwrap(),
            Some(1024 * 1024)
        );
        config.preprocess_max_input_mb = 0;
        assert_eq!(
            config.preprocess_max_decoded_bytes().unwrap(),
            Some(2 * 1024 * 1024)
        );
        for (line, decoded, preprocess) in [
            (0, 0, 0),
            (usize::MAX, 0, 0),
            (1, usize::MAX, 0),
            (1, 0, usize::MAX),
        ] {
            let mut bad = config.clone();
            bad.fastq_max_line_mb = line;
            bad.fastq_max_decoded_mb = decoded;
            bad.preprocess_max_input_mb = preprocess;
            assert!(bad.validate().is_err());
        }
        let mut saved = serde_json::to_value(QuantConfig::default()).unwrap();
        saved.as_object_mut().unwrap().remove("fastq_max_line_mb");
        saved
            .as_object_mut()
            .unwrap()
            .remove("fastq_max_decoded_mb");
        let loaded: QuantConfig = serde_json::from_value(saved).unwrap();
        assert_eq!(loaded.fastq_max_line_mb, 1);
        assert_eq!(loaded.fastq_max_decoded_mb, 0);
    }
    #[test]
    fn mapping_cache_defaults_and_invalid_allowances_are_checked_before_allocation() {
        let config = QuantConfig::default();
        assert_eq!(config.match_cache_bytes().unwrap(), 64 * 1024 * 1024);
        for mb in [0, usize::MAX] {
            let invalid = QuantConfig {
                match_cache_mb: mb,
                ..config.clone()
            };
            assert!(invalid.validate().is_err());
        }
        let mut legacy = serde_json::to_value(&config).unwrap();
        legacy.as_object_mut().unwrap().remove("match_cache_mb");
        let legacy: QuantConfig = serde_json::from_value(legacy).unwrap();
        assert_eq!(legacy.match_cache_mb, 64);
    }
    #[test]
    fn scientific_parameters_must_be_positive_and_finite() {
        let mut config = QuantConfig::default();
        for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            config.single_fragment_length = value;
            assert!(config.validate().is_err());
        }
        config.single_fragment_length = 250.0;
        config.single_fragment_sd = 30.0;
        assert!(config.validate().is_ok());
        config.qc_gate.min_pass_rate = Some(1.5);
        assert!(config.validate().is_err());
    }
    #[test]
    fn shipped_configuration_parses_and_typoed_sections_or_fields_fail() {
        let example = include_str!("../../../configs/rnaa.example.toml");
        let config: ProjectConfig = toml::from_str(example).unwrap();
        config.validate().unwrap();
        for bad in [
            example.replace("[metadata]", "[metdata]"),
            example.replace("minimum_replicates", "minumum_replicates"),
            example.replace("[deseq2]\ndesign", "[deseq2]\ndesgin"),
            example.replace("read_timeout_seconds", "read_timout_seconds"),
        ] {
            assert!(
                toml::from_str::<ProjectConfig>(&bad).is_err(),
                "configuration typo must not be silently ignored"
            );
        }
        let mut future = config;
        future.project.schema_version = 2;
        assert_eq!(
            crate::error::condition(&future.validate().unwrap_err()),
            Some(crate::error::Condition::InvalidConfiguration)
        );
    }

    #[test]
    fn load_rejects_invalid_options_before_execution() -> Result<()> {
        let root = tempfile::tempdir()?;
        let config = root.path().join("rnaa.toml");
        for invalid in [
            "[resolver]\nprovider = 'unsupported'",
            "[resolver]\nfields = ['study_accession']",
            "[resolver]\nfields = ['run_accession']",
            "[resolver]\nfields = ['run_accession', 'study_accession', '']",
            "[resolver]\nfields = ['run_accession', 'study_accession', 'sample_accession,experiment_accession']",
            "[resolver]\nfields = ['run_accession', 'study_accession', 'run_accession']",
            "[download]\nmethod = 'unsupported'",
            "[download]\nmax_transfer_seconds = 9223372036854775807",
            "[refs]\ncustom_cdna = 'reference.fa'",
            "[refs]\ncustom_cdna = 'reference.fa'\ncustom_gtf = \"bad\\u0000.gtf\"",
            "[refs]\norganism = 'unsupported'",
            "[refs]\nensembl = '../../invalid'",
            "[refs]\norganism = 'human'\nensembl = 'M38'",
            "[refs]\nmax_source_line_mb = 8796093022208",
            "[quant]\ntrash_days = 9223372036854775807",
            "[corr]\noutput = 'edges:threshold=1.1'",
            "[corr]\noutput = 'edges:topk=0'",
            "[corr]\ngeneset = 'topvar:0'",
            "[corr]\ngeneset = 'mean_gt:NaN'",
            "[corr]\ngeneset = 'regex:['",
            "[corr]\ngeneset = 'genes:  '",
            "[corr]\nmodel = '~ condition +'",
            "[corr]\nmodel = '~ offset(age) + condition'",
            "[corr]\nmatrix = ''",
            "[corr]\nmatrix = \"bad\\u0000.h5\"",
            "[corr]\ngeneset = \"genes:bad\\u0000.tsv\"",
            "[corr]\nmax_memory_mb = 9223372036854775807",
            "[corr]\nadjust = 'none'\nmax_memory_mb = 9223372036854775807",
            "[corr.modules]\ngmt_path = ''\ntop_genes = 10\nmin_module_size = 2\nneighbors = 20\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[corr.modules]\ngmt_path = \"bad\\u0000.gmt\"\ntop_genes = 10\nmin_module_size = 2\nneighbors = 20\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[corr.modules]\ngmt_path = 'pathways.gmt'\ntop_genes = 10\nmin_module_size = 2\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[deseq2]\ntransform = 'rlog'",
            "[deseq2]\nindependent_filter_alpha = 1.0",
            "[deseq2]\ndesign = '~'",
            "[deseq2]\ndesign = '~ condition ~ batch'",
            "[deseq2]\nreduced_design = '~ (batch'",
        ] {
            fs::write(
                &config,
                format!("[project]\nname = 'test'\nschema_version = 1\n{invalid}"),
            )?;
            let error = ProjectConfig::load(&config).unwrap_err();
            assert_eq!(
                crate::error::condition(&error),
                Some(crate::error::Condition::InvalidConfiguration),
                "{invalid}: {error:#}",
            );
        }
        fs::write(
            &config,
            "[project]\nname = 'test'\nschema_version = 1\n[resolver]\nfields = ['run_accession', 'secondary_study_accession', 'sample_title']",
        )?;
        ProjectConfig::load(&config)?;
        Ok(())
    }

    #[test]
    fn parsed_correlation_specs_keep_request_spelling() -> Result<()> {
        let config: CorrConfig = toml::from_str(
            "method = 'SPEARMAN'\noutput = ' edges:topk=5 '\ngeneset = 'genes: genes.tsv'",
        )?;
        assert_eq!(*config.method.value(), CorrelationMethod::Spearman);
        assert_eq!(*config.output.value(), OutputMode::TopK { k: 5 });
        assert_eq!(*config.geneset.value(), GeneSet::Genes("genes.tsv".into()),);
        let json = serde_json::to_value(config)?;
        assert_eq!(json["method"], "SPEARMAN");
        assert_eq!(json["output"], " edges:topk=5 ");
        assert_eq!(json["geneset"], "genes: genes.tsv");
        Ok(())
    }

    #[test]
    fn gencode_presets_normalize_active_releases_and_preserve_custom_organisms() -> Result<()> {
        let mut config = RefsConfig::default();
        assert_eq!(config.gencode_source()?, (GencodeOrganism::Human, None));
        config.ensembl = "49".into();
        assert_eq!(
            config.gencode_source()?,
            (GencodeOrganism::Human, Some("v49".into()))
        );
        config.organism = "mouse".into();
        config.ensembl = "vM38".into();
        assert_eq!(
            config.gencode_source()?,
            (GencodeOrganism::Mouse, Some("M38".into()))
        );
        config.organism = "custom species".into();
        config.custom_cdna = "custom.fa".into();
        config.custom_gtf = "custom.gtf".into();
        config.validate()?;
        Ok(())
    }
}

#[cfg(test)]
mod nuisance_model_tests {
    use super::*;

    #[test]
    fn correlation_nuisance_model_defaults_explicitly_and_ignores_the_de_design() -> Result<()> {
        // A config that omits [corr] keeps the documented nuisance model,
        // whatever the DE design says.
        let mut config = ProjectConfig::default();
        config.deseq2.design = "~ condition".into();
        let corr: CorrConfig = toml::from_str("")?;
        assert_eq!(corr.adjust, Adjustment::Residualize);
        assert_eq!(corr.model, "~ batch + condition");
        assert_eq!(config.corr.model, corr.model);
        assert_ne!(config.corr.model, config.deseq2.design);
        config.corr.adjust = Adjustment::None;
        config.corr.model = "unused when adjustment is none".into();
        config.deseq2.design = "~ offset(age) + relevel(condition, ref='~control')".into();
        config.validate()?;
        Ok(())
    }
}

#[cfg(test)]
mod initialization_tests {
    use super::*;

    #[test]
    fn configuration_creation_refuses_an_existing_destination() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("rnaa.toml");
        let config = ProjectConfig::default();
        config.create_file(&path)?;
        assert_eq!(
            ProjectConfig::load(&path)?.project.name,
            config.project.name
        );
        let edited = b"# My project\n[project]\nname = 'local fixture'\nschema_version = 1\n";
        fs::write(&path, edited)?;
        assert!(config.create_file(&path).is_err());
        assert_eq!(fs::read(&path)?, edited);
        assert_eq!(fs::read_dir(root.path())?.count(), 1);
        Ok(())
    }
}
