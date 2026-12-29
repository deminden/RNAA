use std::collections::BTreeMap;
use std::fmt::{Display, Formatter};
use std::path::{Path, PathBuf};
use std::str::FromStr;

use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};

use crate::catalog_enum::catalog_enum;
use crate::config::MetadataMergeStrategy;
use crate::layout::LayoutChange;
use crate::manifest::ManifestArtifact;
use crate::state::{ProjectStageState, RunState};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectRecord {
    pub project_id: String,
    pub root_dir: String,
    pub created_at: String,
    pub config_json: String,
}

catalog_enum! {
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
    pub enum InputType {
        Run => "RUN",
        Study => "STUDY",
        Project => "PROJECT",
        Submission => "SUBMISSION",
        Experiment => "EXPERIMENT",
        Sample => "SAMPLE",
        SampleInclude => "SAMPLE_INCLUDE",
        SampleExclude => "SAMPLE_EXCLUDE",
        FilterInclude => "FILTER_INCLUDE",
        FilterExclude => "FILTER_EXCLUDE",
        Local => "LOCAL",
    }
    invalid = "unknown input type: "
}

impl InputType {
    pub fn from_accession(accession: &str) -> Result<Self> {
        let upper = accession.to_ascii_uppercase();
        let digits = upper.trim_start_matches(|letter: char| letter.is_ascii_uppercase());
        let prefix = &upper[..upper.len() - digits.len()];
        let numbered = !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit());
        let kind = match prefix {
            _ if !numbered => None,
            "SRR" | "ERR" | "DRR" => Some(Self::Run),
            "SRP" | "ERP" | "DRP" => Some(Self::Study),
            "SRX" | "ERX" | "DRX" => Some(Self::Experiment),
            "SRA" | "ERA" | "DRA" => Some(Self::Submission),
            "SRS" | "ERS" | "DRS" => Some(Self::Sample),
            _ if prefix.starts_with("PRJ") => Some(Self::Project),
            _ if prefix.starts_with("SAM") => Some(Self::Sample),
            _ => None,
        };
        if let Some(kind) = kind {
            return Ok(kind);
        }
        if numbered && matches!(prefix, "GSE" | "GSM") {
            bail!(
                "{accession} is a GEO accession, which the sequence archives do not know; use the BioProject (PRJNA...) or the SRA accession (SRP..., SRX...) on its GEO page"
            );
        }
        bail!(
            "{accession} is not a supported accession; RNAA takes runs (SRR, ERR, DRR), experiments (SRX), samples (SRS, SAMN), studies (SRP, PRJNA) and submissions (SRA, DRA)"
        )
    }

    /// Whether inputs of this kind add runs, instead of selecting among them.
    pub fn adds_runs(self) -> bool {
        !matches!(
            self,
            Self::SampleInclude | Self::SampleExclude | Self::FilterInclude | Self::FilterExclude
        )
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InputRecord {
    pub project_id: String,
    pub input_id: String,
    pub input_type: InputType,
    pub added_at: String,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum LibraryLayout {
    Single,
    Paired,
    /// Two mates in one read stream, one after the other. Extraction splits
    /// them, so the reads are those of a paired run from then on.
    PairedJoined,
    #[default]
    Unknown,
}

impl LibraryLayout {
    /// Infer the layout of a nonempty, complete FASTQ group from its role counts.
    pub fn from_fastq_counts(single: usize, first: usize, second: usize) -> Option<Self> {
        match (single, first, second) {
            (single, 0, 0) if single > 0 => Some(Self::Single),
            (0, first, second) if first > 0 && first == second => Some(Self::Paired),
            _ => None,
        }
    }

    /// The layout of the reads that later stages use.
    pub fn of_reads(self) -> Self {
        match self {
            Self::PairedJoined => Self::Paired,
            layout => layout,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Single => "SINGLE",
            Self::Paired => "PAIRED",
            Self::PairedJoined => "PAIRED_JOINED",
            Self::Unknown => "UNKNOWN",
        }
    }

    /// Raw FASTQ roles in mate order, one of each for a single lane.
    pub fn raw_fastq_roles(self) -> &'static [ArtifactKind] {
        match self {
            Self::Single => &ArtifactKind::RAW_FASTQS[..1],
            Self::Paired | Self::PairedJoined => &ArtifactKind::RAW_FASTQS[1..],
            Self::Unknown => &[],
        }
    }
}

impl Display for LibraryLayout {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for LibraryLayout {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.to_ascii_uppercase().as_str() {
            "SINGLE" => Ok(Self::Single),
            "PAIRED" => Ok(Self::Paired),
            "PAIRED_JOINED" => Ok(Self::PairedJoined),
            "" | "UNKNOWN" => Ok(Self::Unknown),
            _ => bail!("unknown library layout: {value}"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RemoteFileKind {
    Fastq,
    FastqR1,
    FastqR2,
    /// One file with both mates, one after the other. It is unpacked like an archive.
    FastqJoined,
    Sra,
    Submitted,
}

impl RemoteFileKind {
    pub fn is_fastq(self) -> bool {
        matches!(
            self,
            Self::Fastq | Self::FastqR1 | Self::FastqR2 | Self::FastqJoined
        )
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Fastq => "FASTQ",
            Self::FastqR1 => "FASTQ_R1",
            Self::FastqR2 => "FASTQ_R2",
            Self::FastqJoined => "FASTQ_JOINED",
            Self::Sra => "SRA",
            Self::Submitted => "SUBMITTED",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RemoteFile {
    pub url: String,
    pub md5: Option<String>,
    pub bytes: Option<u64>,
    pub kind: RemoteFileKind,
    pub basename: String,
    /// Set if the layout of the run was taken from the reads of this file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layout_change: Option<LayoutChange>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunRecord {
    pub project_id: String,
    pub study_accession: String,
    pub source_study_accession: Option<String>,
    pub run_accession: String,
    pub sample_accession: Option<String>,
    pub experiment_accession: Option<String>,
    pub library_layout: LibraryLayout,
    pub instrument_platform: Option<String>,
    pub instrument_model: Option<String>,
    pub remote_files: Vec<RemoteFile>,
    pub metadata: BTreeMap<String, String>,
    pub state: RunState,
    pub last_error: Option<String>,
    pub updated_at: String,
}

/// The catalog fields rendered in the project run table.
pub struct ReportRun {
    pub run_accession: String,
    pub sample_accession: Option<String>,
    pub state: RunState,
    pub qc: Option<ReportRunQc>,
    pub quantification: Option<(String, Option<ManifestArtifact>)>,
}

pub struct ReportRunQc {
    pub gate_passed: bool,
    pub gate_reason: Option<String>,
    pub pass_rate: f64,
    /// Reads before trimming, and those that it dropped for each reason.
    pub reads: u64,
    pub low_quality: u64,
    pub low_complexity: u64,
    pub too_many_n: u64,
    pub too_short: u64,
}

impl RunRecord {
    /// Metadata field with the layout that a metadata table or the reads replaced.
    pub const DECLARED_LAYOUT: &str = "declared_library_layout";

    /// Why the layout is not the declared one, if RNAA took it from the reads.
    pub fn layout_change(&self) -> Option<&LayoutChange> {
        self.remote_files
            .iter()
            .find_map(|file| file.layout_change.as_ref())
    }

    /// Create a run with no recorded metadata, sources or errors.
    pub fn new(
        project_id: impl Into<String>,
        study_accession: impl Into<String>,
        run_accession: impl Into<String>,
        library_layout: LibraryLayout,
        state: RunState,
    ) -> Self {
        Self {
            project_id: project_id.into(),
            study_accession: study_accession.into(),
            source_study_accession: None,
            run_accession: run_accession.into(),
            sample_accession: None,
            experiment_accession: None,
            library_layout,
            instrument_platform: None,
            instrument_model: None,
            remote_files: Vec::new(),
            metadata: BTreeMap::new(),
            state,
            last_error: None,
            updated_at: crate::util::now_rfc3339(),
        }
    }
}

catalog_enum! {
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
    pub enum ArtifactKind {
        FastqR1 => "FASTQ_R1",
        FastqR2 => "FASTQ_R2",
        FastqSingle => "FASTQ_SINGLE",
        FastqTrimmedR1 => "FASTQ_TRIMMED_R1",
        FastqTrimmedR2 => "FASTQ_TRIMMED_R2",
        FastqTrimmedSingle => "FASTQ_TRIMMED_SINGLE",
        PreprocessReport => "PREPROCESS_REPORT",
        Sra => "SRA",
        QuantAbundanceH5 => "ABUNDANCE_H5",
        QuantRunInfo => "RUN_INFO_JSON",
        QuantUniqueCounts => "UNIQUE_COUNTS",
        QuantBootstrapSummary => "BOOTSTRAP_SUMMARY",
        QuantBootstraps => "BOOTSTRAPS",
        QuantBootstrapDraws => "BOOTSTRAP_DRAWS",
        Counts => "COUNTS",
        UniqueForward => "UNIQUE_FORWARD",
        UniqueReverse => "UNIQUE_REVERSE",
        NormalizedCounts => "NORM_COUNTS",
        SizeFactors => "SIZE_FACTORS",
        Vst => "VST",
        DeTable => "DE_TABLE",
        TranscriptDeTable => "TRANSCRIPT_DE_TABLE",
        TranscriptCounts => "TRANSCRIPT_COUNTS",
        CorrEdges => "CORR_EDGES",
        CorrDense => "CORR_DENSE",
        CorrModules => "CORR_MODULES",
        EnrichmentTable => "ENRICHMENT_TABLE",
        AdjustedMatrix => "ADJUSTED_MATRIX",
        SelectedMatrix => "SELECTED_MATRIX",
        /// Operational ownership of a sealed file without promoting a scientific role.
        SealedAuxiliary => "SEALED_AUXILIARY",
        ReferenceCdna => "REFERENCE_CDNA",
        ReferenceGtf => "REFERENCE_GTF",
        ReferenceIndex => "REFERENCE_INDEX",
        ReferenceTx2Gene => "REFERENCE_TX2GENE",
        ReferenceGeneAnnotation => "REFERENCE_GENE_ANNOTATION",
        Samplesheet => "SAMPLESHEET",
        Manifest => "MANIFEST",
    }
    invalid = "unknown artifact kind: "
}

impl ArtifactKind {
    pub const RAW_FASTQS: [Self; 3] = [Self::FastqSingle, Self::FastqR1, Self::FastqR2];
    pub const TRIMMED_FASTQS: [Self; 3] = [
        Self::FastqTrimmedSingle,
        Self::FastqTrimmedR1,
        Self::FastqTrimmedR2,
    ];

    pub fn is_raw_fastq(self) -> bool {
        Self::RAW_FASTQS.contains(&self)
    }

    pub fn is_trimmed_fastq(self) -> bool {
        Self::TRIMMED_FASTQS.contains(&self)
    }

    /// Determine the library layout from a complete group of raw FASTQ roles.
    pub fn raw_fastq_layout<'a>(kinds: impl IntoIterator<Item = &'a str>) -> Option<LibraryLayout> {
        let mut counts = [0_usize; 3];
        for kind in kinds {
            counts[Self::RAW_FASTQS
                .iter()
                .position(|role| role.as_str() == kind)?] += 1;
        }
        let [single, first, second] = counts;
        LibraryLayout::from_fastq_counts(single, first, second)
    }

    pub(crate) fn is_raw_fastq_name(name: &str) -> bool {
        Self::RAW_FASTQS.iter().any(|kind| kind.as_str() == name)
    }

    pub(crate) fn is_trimmed_fastq_name(name: &str) -> bool {
        Self::TRIMMED_FASTQS
            .iter()
            .any(|kind| kind.as_str() == name)
    }
}

/// An output file and its role, declared by the stage that produces it.
pub type StageOutput = (ArtifactKind, PathBuf);

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArtifactRecord {
    pub project_id: String,
    pub run_accession: Option<String>,
    pub kind: ArtifactKind,
    pub path: String,
    #[serde(default)]
    pub blob_id: Option<String>,
    #[serde(default)]
    pub shared_path: Option<String>,
    pub checksum_type: String,
    pub checksum: String,
    pub bytes: u64,
    pub created_at: String,
}

impl ArtifactRecord {
    /// Build a local record under the producer's declared role.
    pub fn local(
        project_id: &str,
        run_accession: Option<&str>,
        kind: ArtifactKind,
        witness: ManifestArtifact,
    ) -> Self {
        Self {
            project_id: project_id.into(),
            run_accession: run_accession.map(str::to_owned),
            kind,
            path: witness.path,
            blob_id: None,
            shared_path: None,
            checksum_type: witness.checksum_type,
            checksum: witness.checksum,
            bytes: witness.bytes,
            created_at: crate::util::now_rfc3339(),
        }
    }

    /// Compare the recorded path and content; callers verify the role separately.
    pub fn matches_witness(&self, witness: &ManifestArtifact) -> bool {
        self.path == witness.path
            && self.checksum_type == witness.checksum_type
            && self.checksum == witness.checksum
            && self.bytes == witness.bytes
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SharedBlobRecord {
    pub blob_id: String,
    pub storage_path: String,
    pub checksum: String,
    pub bytes: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MetadataOverrideRecord {
    pub id: i64,
    pub project_id: String,
    pub source_path: String,
    pub stored_path: String,
    pub merge_strategy: MetadataMergeStrategy,
    pub added_at: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EventRecord {
    pub id: i64,
    pub project_id: String,
    pub ts: String,
    pub run_accession: Option<String>,
    pub stage: String,
    pub message: String,
    pub context: serde_json::Value,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectStageRecord {
    pub project_id: String,
    pub stage: String,
    pub state: ProjectStageState,
    pub last_error: Option<String>,
    pub updated_at: String,
}

pub use rnaa_analysis::contrast::ContrastSpec;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReferenceBundle {
    pub id: String,
    pub organism: String,
    pub ensembl_release: String,
    pub cdna_path: PathBuf,
    pub gtf_path: PathBuf,
    pub kallisto_index_path: PathBuf,
    pub tx2gene_path: PathBuf,
    pub gene_annotation_path: Option<PathBuf>,
    pub manifest_path: PathBuf,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QuantArtifacts {
    pub run_accession: String,
    pub out_dir: PathBuf,
    pub abundance_h5: PathBuf,
    pub run_info_json: PathBuf,
    /// Written only when unique fragments were requested.
    pub unique_counts: PathBuf,
    /// Mean and spread of the bootstrap samples, unless there are none.
    pub bootstrap_summary: PathBuf,
    /// Every bootstrap sample, in the file format of kallisto.
    pub bootstraps: PathBuf,
    /// The same samples in the compact format of RNAA.
    pub bootstrap_draws: PathBuf,
    pub manifest_path: PathBuf,
}

impl QuantArtifacts {
    pub const ABUNDANCE_H5: &str = "abundance.h5";
    pub const RUN_INFO: &str = "run_info.json";
    pub const UNIQUE_COUNTS: &str = "unique_counts.tsv";
    pub const BOOTSTRAP_SUMMARY: &str = "bootstrap_summary.h5";
    pub const BOOTSTRAPS: &str = "bootstraps.h5";
    pub const BOOTSTRAP_DRAWS: &str = "bootstrap_draws.h5";
    pub const MANIFEST: &str = "rnaa_quant_manifest.json";
    pub const EXTERNAL_ABUNDANCE: &str = "abundance.tsv";
    /// Trimming report that came with counts from outside.
    pub const EXTERNAL_TRIMMING: &str = "fasterp.json";
    pub const EXTERNAL_DECLARATION: &str = "rnaa_quant_import.json";
    pub const DATA_KINDS: [ArtifactKind; 2] =
        [ArtifactKind::QuantAbundanceH5, ArtifactKind::QuantRunInfo];

    pub fn for_run(paths: &crate::ProjectPaths, run: &str) -> Self {
        Self::in_directory(run, paths.quant_run_dir(run))
    }

    pub fn in_directory(run: &str, out_dir: PathBuf) -> Self {
        Self {
            run_accession: run.into(),
            abundance_h5: out_dir.join(Self::ABUNDANCE_H5),
            run_info_json: out_dir.join(Self::RUN_INFO),
            unique_counts: out_dir.join(Self::UNIQUE_COUNTS),
            bootstrap_summary: out_dir.join(Self::BOOTSTRAP_SUMMARY),
            bootstraps: out_dir.join(Self::BOOTSTRAPS),
            bootstrap_draws: out_dir.join(Self::BOOTSTRAP_DRAWS),
            manifest_path: out_dir.join(Self::MANIFEST),
            out_dir,
        }
    }

    /// Files that a run has only if they were asked for.
    pub fn optional_paths(&self) -> [(ArtifactKind, &Path); 4] {
        [
            (ArtifactKind::QuantUniqueCounts, &self.unique_counts),
            (ArtifactKind::QuantBootstrapSummary, &self.bootstrap_summary),
            (ArtifactKind::QuantBootstraps, &self.bootstraps),
            (ArtifactKind::QuantBootstrapDraws, &self.bootstrap_draws),
        ]
    }

    pub fn data_paths(&self) -> [&Path; 2] {
        [&self.abundance_h5, &self.run_info_json]
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreprocessQcRecord {
    pub project_id: String,
    pub run_accession: String,
    pub report_path: String,
    pub mode: String,
    pub threads: u64,
    pub total_reads_before: u64,
    pub passed_reads: u64,
    pub failed_reads: u64,
    pub pass_rate: f64,
    pub failed_rate: f64,
    pub low_quality_reads: u64,
    pub low_complexity_reads: u64,
    pub too_many_n_reads: u64,
    pub too_short_reads: u64,
    pub duplicated_reads: u64,
    pub duplication_rate: Option<f64>,
    pub adapter_trimmed_reads: u64,
    pub adapter_trimmed_bases: u64,
    pub gate_passed: bool,
    pub gate_reason: Option<String>,
    pub updated_at: String,
}

pub use rnaa_analysis::correlation::CorrelationMethod;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum OutputMode {
    TopK { k: usize },
    Threshold { min_abs_r: f64 },
    Dense,
}

impl OutputMode {
    pub fn validate(self) -> Result<()> {
        use crate::error::Condition;
        match self {
            Self::TopK { k: 0 } => Err(Condition::InvalidInput
                .with_message("top-k correlation requires k greater than zero")),
            Self::Threshold { min_abs_r } if !(0.0..=1.0).contains(&min_abs_r) => {
                Err(Condition::InvalidInput
                    .with_message("correlation threshold must be finite and within [0, 1]"))
            }
            _ => Ok(()),
        }
    }
}

impl FromStr for OutputMode {
    type Err = anyhow::Error;

    /// Parse `dense`, `edges:topk=N` or `edges:threshold=R` (case-insensitive).
    fn from_str(spec: &str) -> Result<Self> {
        use anyhow::Context;
        let normalized = spec.trim().to_ascii_lowercase();
        let mode = if normalized == "dense" {
            Self::Dense
        } else if let Some(value) = normalized.strip_prefix("edges:topk=") {
            let k = value
                .parse::<usize>()
                .with_context(|| format!("invalid topk value in output spec '{spec}'"))?;
            Self::TopK { k }
        } else if let Some(value) = normalized.strip_prefix("edges:threshold=") {
            let min_abs_r = value
                .parse::<f64>()
                .with_context(|| format!("invalid threshold value in output spec '{spec}'"))?;
            Self::Threshold { min_abs_r }
        } else {
            bail!(
                "unsupported output spec '{spec}'; expected dense | edges:topk=N | edges:threshold=R"
            );
        };
        mode.validate()
            .with_context(|| format!("invalid output spec '{spec}'"))?;
        Ok(mode)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum GeneSet {
    All,
    TopVariance(usize),
    MeanGreater(f64),
    Genes(PathBuf),
    Pattern(String),
    Biotype(String),
}

impl GeneSet {
    pub const REGEX_BYTES: usize = 10 * 1024 * 1024;
    pub const REGEX_CACHE_BYTES: usize = 2 * 1024 * 1024;

    pub fn compile_pattern(pattern: &str) -> Result<regex::Regex, regex::Error> {
        regex::RegexBuilder::new(pattern)
            .size_limit(Self::REGEX_BYTES)
            .dfa_size_limit(Self::REGEX_CACHE_BYTES)
            .build()
    }
}

impl FromStr for GeneSet {
    type Err = anyhow::Error;

    fn from_str(spec: &str) -> Result<Self> {
        use anyhow::Context;
        let spec = spec.trim();
        if spec.is_empty() || spec.eq_ignore_ascii_case("all") {
            return Ok(Self::All);
        }
        let (kind, value) = spec
            .split_once(':')
            .with_context(|| format!("unsupported geneset spec '{spec}'"))?;
        let value = value.trim();
        match kind {
            "topvar" => {
                let n: usize = value
                    .parse()
                    .with_context(|| format!("invalid topvar geneset: '{spec}'"))?;
                if n == 0 {
                    bail!("topvar geneset must select at least one gene");
                }
                Ok(Self::TopVariance(n))
            }
            "mean_gt" => {
                let minimum: f64 = value
                    .parse()
                    .with_context(|| format!("invalid mean_gt geneset: '{spec}'"))?;
                if !minimum.is_finite() {
                    bail!("mean_gt geneset threshold must be finite");
                }
                Ok(Self::MeanGreater(minimum))
            }
            "genes" if !value.is_empty() => Ok(Self::Genes(value.into())),
            "genes" => bail!("genes: geneset requires a path"),
            "regex" => {
                Self::compile_pattern(value)
                    .with_context(|| format!("invalid regex geneset '{spec}'"))?;
                Ok(Self::Pattern(value.into()))
            }
            "biotype" if !value.is_empty() => Ok(Self::Biotype(value.into())),
            "biotype" => bail!("biotype selection requires a nonempty gene biotype"),
            _ => bail!("unsupported geneset spec '{spec}'"),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResolvedProject {
    pub runs: Vec<RunRecord>,
    pub metadata_columns: Vec<String>,
    pub unresolved: Vec<UnresolvedInput>,
    /// Runs whose archive could not be looked up at NCBI.
    pub failed_lookups: Vec<UnresolvedInput>,
}

impl ResolvedProject {
    /// The event that records a resolution.
    pub const EVENT: &str = "resolved inputs to run metadata";
}

/// An accession that gave no run, while others did.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct UnresolvedInput {
    pub accession: String,
    pub reason: String,
    pub failure: crate::error::Failure,
}

impl UnresolvedInput {
    pub fn new(accession: &str, error: &anyhow::Error) -> Self {
        Self {
            accession: accession.into(),
            reason: format!("{error:#}"),
            failure: crate::error::Failure::of(error),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::InputType;

    #[test]
    fn accessions_have_a_known_prefix_and_a_number() {
        for (accession, kind) in [
            ("DRA008311", InputType::Submission),
            ("sra1000000", InputType::Submission),
            ("ERX1", InputType::Experiment),
            ("DRR175998", InputType::Run),
            ("PRJDB7993", InputType::Project),
            ("SAMEA104", InputType::Sample),
        ] {
            assert_eq!(InputType::from_accession(accession).unwrap(), kind);
        }
        for text in ["", "SRR", "samples.tsv", "SRR1.sra", "E-MTAB-5061", "123"] {
            assert!(InputType::from_accession(text).is_err(), "{text}");
        }
        let geo = InputType::from_accession("GSE1234").unwrap_err();
        assert!(geo.to_string().contains("BioProject"), "{geo}");
    }

    #[test]
    fn detects_sample_accessions() {
        assert_eq!(
            InputType::from_accession("SRS123").unwrap(),
            InputType::Sample
        );
        assert_eq!(
            InputType::from_accession("SAMN123").unwrap(),
            InputType::Sample
        );
    }
}
