mod limits;
mod quant;
pub use limits::CountLimits;
pub use quant::{PreprocessQcGate, QuantConfig, QuantStrand};
mod analysis;
use analysis::validate_path;
pub use analysis::{
    CorrConfig, CorrModuleConfig, DEFAULT_MODULE_NEIGHBORS, Deseq2Config, Resolution,
};
use std::fs;
use std::io::Write;
use std::path::Path;
use std::time::{Duration, Instant};

use anyhow::{Context, Result};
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
    #[serde(default, skip_serializing_if = "CountLimits::is_default")]
    pub qc: CountLimits,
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
        self.qc.validate()?;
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
    /// Connections of all downloads together; 0 finds the number by measuring.
    pub connections: usize,
    pub concurrency: usize,
    /// Up to so many files at once while a command counts runs too and its processors
    /// have nothing to do; 0 leaves it at `concurrency`.
    #[serde(skip_serializing_if = "no_files")]
    pub most_files: usize,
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

fn no_files(files: &usize) -> bool {
    *files == 0
}

impl Default for DownloadConfig {
    fn default() -> Self {
        const TIMEOUT_SECONDS: u64 = 30;
        Self {
            connections: 0,
            concurrency: 2,
            most_files: 0,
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
        if self.connections > 512 {
            anyhow::bail!("download.connections must be between 0 and 512");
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
    /// Where commands work on the catalog of the project. Empty: in the project, or on
    /// local disk if the project is on a network filesystem. `project`: always in the
    /// project. Otherwise a local directory.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub catalog_dir: String,
    /// A directory where projects share the bootstrap samples that `deseq2` draws. Empty:
    /// each project keeps its own.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub bootstrap_cache: String,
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

fn default_resolver_fields() -> Vec<String> {
    [
        "run_accession",
        "study_accession",
        "secondary_study_accession",
        "sample_accession",
        "secondary_sample_accession",
        "experiment_accession",
        "library_layout",
        "library_strategy",
        "library_selection",
        "library_source",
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

#[cfg(test)]
mod checked_tests;

#[cfg(test)]
mod tests;
