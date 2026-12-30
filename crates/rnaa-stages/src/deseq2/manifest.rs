//! What the manifest of an analysis records.
use super::*;

/// What the manifest records about the gene-level fit, without its matrices.
pub(super) struct FitRecord {
    pub(super) dispersion: fitting::DispersionFit,
    pub(super) warnings: Vec<rnaa_analysis::deseq2::warnings::FitWarning>,
    pub(super) refitted_genes: usize,
}

impl FitRecord {
    pub(super) fn of(fit: fitting::Fit) -> Self {
        Self {
            dispersion: fit.dispersion,
            warnings: fit.warnings,
            refitted_genes: fit.replacement.refitted_genes,
        }
    }
}

/// How a contrast was estimated and its table filtered.
#[derive(Serialize)]
pub(super) struct RecordedContrast {
    /// Not known for a likelihood-ratio test of a whole term.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) estimability: Option<Estimability>,
    #[serde(flatten)]
    pub(super) policy: results::ResultPolicy,
}

/// Everything the DE manifest records besides inputs and outputs.
pub(super) struct ManifestParts<'a> {
    pub(super) job: &'a DeseqJob<'a>,
    pub(super) started_at: String,
    pub(super) config: &'a ProjectConfig,
    pub(super) sample_plan: &'a crate::sample_plan::SamplePlan,
    pub(super) has_length_offsets: bool,
    pub(super) fit: &'a FitRecord,
    pub(super) reduced_design: Option<&'a str>,
    pub(super) result_policies: &'a BTreeMap<&'a str, RecordedContrast>,
    pub(super) cohort_qc: &'a cohort_qc::CohortQc,
    pub(super) isoforms: Option<isoforms::Summary<'a>>,
    pub(super) genes: u64,
    pub(super) samples: &'a [String],
    pub(super) import_diagnostics: &'a [ImportDiagnostics],
}

#[derive(Serialize)]
pub(super) struct DeseqParameters<'a> {
    pub(super) design: &'a str,
    pub(super) design_columns: Vec<&'a String>,
    #[serde(flatten)]
    pub(super) identity: DeseqManifestIdentity<'a>,
    pub(super) reference: ManifestReference<'a>,
    pub(super) test: &'static str,
    pub(super) size_factors_kind: &'static str,
    pub(super) sample_plan: &'a crate::sample_plan::SamplePlan,
    pub(super) pooling_policy: &'static str,
    pub(super) outlier_policy: &'static str,
    pub(super) outlier_refitted_genes: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) isoforms_failed: Option<&'a str>,
    pub(super) quant_engine: &'static str,
    pub(super) de_engine_version: &'static str,
    pub(super) import_algorithm_version: u32,
    pub(super) dispersion_fit: &'a fitting::DispersionFit,
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    pub(super) fit_warnings: &'a [rnaa_analysis::deseq2::warnings::FitWarning],
    pub(super) result_policy: &'static str,
    pub(super) result_policies: &'a BTreeMap<&'a str, RecordedContrast>,
    pub(super) cohort_qc: &'a cohort_qc::CohortQc,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) isoforms: Option<isoforms::Summary<'a>>,
    pub(super) import_diagnostics: &'a [crate::tximport::ImportDiagnostics],
    pub(super) samples: &'a [String],
    pub(super) contrasts: Vec<String>,
    pub(super) input_checksums: DeseqInputChecksums<'a>,
}

/// The producer parameters that shared DE consumers validate before reuse.
#[derive(Serialize, Deserialize, PartialEq)]
pub struct DeseqManifestIdentity<'a> {
    pub genes: u64,
    pub(super) de_engine: &'a str,
    pub(super) de_algorithm_version: u32,
    pub(super) dispersion_fit_policy: &'a str,
    pub(super) transform: Transform,
    pub(super) counts_from_abundance: CountMode,
    pub(super) independent_filter_alpha: f64,
    pub(super) wald_threshold: Option<WaldThreshold>,
    pub(super) lfc_shrinkage: Option<LfcShrinkage>,
    pub(super) reduced_design: Option<&'a str>,
}

impl<'a> DeseqManifestIdentity<'a> {
    pub fn new(config: &Deseq2Config, reduced_design: Option<&'a str>, genes: u64) -> Self {
        Self {
            genes,
            de_engine: "rsdeseq2",
            de_algorithm_version: DE_ALGORITHM_VERSION,
            dispersion_fit_policy: DISPERSION_FIT_POLICY,
            transform: Transform::Vst,
            counts_from_abundance: config.counts_from_abundance,
            independent_filter_alpha: config.filter_alpha(),
            wald_threshold: config.wald_threshold,
            lfc_shrinkage: config.lfc_shrinkage,
            reduced_design,
        }
    }
}

#[derive(Serialize)]
pub(super) struct ManifestReference<'a> {
    pub(super) id: &'a str,
    pub(super) organism: &'a str,
    pub(super) release: &'a str,
}

#[derive(Serialize)]
pub struct DeseqInputChecksums<'a> {
    pub(super) samplesheet_sha256: &'a str,
    pub(super) tx2gene_sha256: &'a str,
    pub(super) abundance_sha256: BTreeMap<&'a str, &'a str>,
}

impl<'a> DeseqInputChecksums<'a> {
    /// Describe the inputs consumed by the fit or selected for local reuse.
    pub fn from_witnesses(inputs: &'a [ManifestArtifact]) -> Result<Self> {
        Ok(Self {
            samplesheet_sha256: &required_input(inputs, "SAMPLESHEET")?.checksum,
            tx2gene_sha256: &required_input(inputs, "TX2GENE")?.checksum,
            abundance_sha256: inputs
                .iter()
                .filter_map(|source| {
                    source
                        .kind
                        .strip_prefix("ABUNDANCE:")
                        .map(|run| (run, source.checksum.as_str()))
                })
                .collect(),
        })
    }
}

pub(super) fn producer_manifest(parts: ManifestParts<'_>) -> Result<StageManifest> {
    let ManifestParts {
        job,
        started_at,
        config,
        sample_plan,
        has_length_offsets,
        fit,
        reduced_design,
        result_policies,
        cohort_qc,
        isoforms,
        genes,
        samples,
        import_diagnostics,
    } = parts;
    let options = &job.request.request.parameters;
    let design = &options.design_contract;
    let inputs = &job.request.inputs;
    let reference = job.reference;
    let envelope = StageManifest::completed("deseq2", job.project_id, started_at);
    Ok(StageManifest {
        parameters: serde_json::to_value(DeseqParameters {
            design: &design.formula,
            design_columns: design.metadata.columns.keys().collect(),
            identity: DeseqManifestIdentity::new(&config.deseq2, reduced_design, genes),
            reference: ManifestReference {
                id: &reference.id,
                organism: &reference.organism,
                release: &reference.ensembl_release,
            },
            test: if reduced_design.is_some() { "likelihood_ratio" } else { "wald" },
            size_factors_kind: if has_length_offsets {
                "centered_summary_with_length_offsets"
            } else {
                "sample_size_factors"
            },
            sample_plan,
            pooling_policy: "fractional_transcript_mass_v1",
            outlier_policy: match config.deseq2.outlier_replacement {
                true => "cooks_replacement_min_replicates_7_then_cutoff",
                false => "cooks_cutoff",
            },
            outlier_refitted_genes: fit.refitted_genes,
            isoforms_failed: config.deseq2.isoforms_failed.as_deref(),
            quant_engine: "kallistors",
            de_engine_version: crate::engines::RSDESEQ2,
            import_algorithm_version: IMPORT_ALGORITHM_VERSION,
            dispersion_fit: &fit.dispersion,
            fit_warnings: &fit.warnings,
            result_policy: "deseq2_cooks_then_independent_filtering_v1",
            result_policies,
            cohort_qc,
            isoforms,
            import_diagnostics,
            samples,
            contrasts: options.contrasts.iter()
                .map(|contrast| format!("{}:{}-{}", contrast.factor, contrast.level_a, contrast.level_b))
                .collect(),
            input_checksums: DeseqInputChecksums::from_witnesses(inputs)?,
        })?,
        tool_versions: BTreeMap::from([
            ("rsdeseq2".to_string(), crate::engines::RSDESEQ2.to_string()),
            ("kallistors".to_string(), crate::engines::KALLISTORS.to_string()),
        ]),
        notes: vec!["Native Rust transcript-to-gene import and rsdeseq2 fitting; no R runtime or Bioconductor packages required.".to_string()],
        ..envelope
    })
}
