//! Cohort-stage requests captured before fitting and verified before publication.
use anyhow::{Context, Result, bail};
use rnaa_storage::config::{
    Adjustment, CorrModuleConfig, CountMode, Deseq2Config, ParsedSpec, ProjectConfig, Transform,
};
use rnaa_storage::fingerprint::StageRequest;
use rnaa_storage::model::{CorrelationMethod, OutputMode};
use rnaa_storage::{
    ContrastSpec, Fence, ManifestArtifact, ProjectPaths, ReferenceBundle, StageManifest,
    error::Condition,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
#[cfg(test)]
use std::fs;
use std::path::Path;
mod correlation_inputs;
mod frozen;
mod metadata;
mod producer;
pub use producer::DeProducerDescriptor;
mod policy;
mod publication;
pub use publication::verify_producer_payloads;
mod reused_metadata;
pub use correlation_inputs::{CorrelationRequestInputs, ModelPreparation};
pub use frozen::{FrozenAnalysisRequest, FrozenCorrelationRequest};
#[cfg(test)]
mod lifecycle_tests;
pub use policy::PendingSettings;
use policy::{DeInferenceOptions, ObservedConfig};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnalysisRequest<P> {
    pub request: StageRequest<P>,
    pub inputs: Vec<ManifestArtifact>,
    policy: Option<ObservedConfig>,
    observations: Vec<ManifestArtifact>,
}

/// Required single-valued roles must have exactly one witness.
pub fn required_input<'a>(
    inputs: &'a [ManifestArtifact],
    role: &str,
) -> Result<&'a ManifestArtifact> {
    rnaa_runtime::exactly_one(inputs.iter().filter(|input| input.kind == role))
        .with_context(|| format!("scientific request requires one unambiguous {role} witness"))
}

impl<P> AnalysisRequest<P> {
    /// Mutable source observations fence this attempt but are not retained inputs.
    pub fn observe_input(&mut self, input: ManifestArtifact) {
        self.observations.push(input);
    }

    /// Write the verified input bytes to a new path with the same basename.
    /// The copy carries the source digest for later input verification.
    pub fn copy_input_checked(&mut self, role: &str, path: &Path, fence: &Fence<'_>) -> Result<()> {
        let matching = self.inputs.iter_mut().filter(|input| input.kind == role);
        let Some(input) = rnaa_runtime::exactly_one(matching) else {
            bail!("copying requires one unambiguous input role '{role}'");
        };
        if Path::new(&input.path).file_name() != path.file_name() {
            bail!("copying input '{role}' requires its original basename");
        }
        *input = input.copy_to(path, fence)?;
        Ok(())
    }
    pub fn verify_inputs(&self, fence: &Fence<'_>) -> Result<()> {
        fence.poll()?;
        for input in self.inputs.iter().chain(&self.observations) {
            input.require_current(
                fence,
                format_args!("analysis input changed during computation: {}", input.path),
            )?;
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeOptions {
    input_contract_version: u32,
    output_contract_version: u32,
    pub(crate) design: String,
    transform: Transform,
    counts_from_abundance: CountMode,
    #[serde(flatten)]
    inference: DeInferenceOptions,
    pub(crate) contrasts: Vec<ContrastSpec>,
    samples: Vec<String>,
    pub(crate) sample_plan: crate::sample_plan::SampleMembershipPlan,
    #[serde(with = "crate::design::scientific")]
    pub(crate) design_contract: crate::design::DesignContract,
}

impl DeOptions {
    fn for_design(
        config: &Deseq2Config,
        contrasts: Vec<ContrastSpec>,
        samples: Vec<String>,
        sample_plan: &crate::sample_plan::SamplePlan,
        design_contract: crate::design::DesignContract,
    ) -> Self {
        Self {
            input_contract_version: 1,
            output_contract_version: 2,
            design: design_contract.formula.clone(),
            transform: Transform::Vst,
            counts_from_abundance: config.counts_from_abundance,
            inference: DeInferenceOptions::capture(config),
            contrasts,
            samples,
            sample_plan: sample_plan.membership(),
            design_contract,
        }
    }

    fn matches_settings(&self, config: &Deseq2Config) -> bool {
        self.design == config.design
            && self.counts_from_abundance == config.counts_from_abundance
            && self.inference.matches(config)
    }
}

fn de_engines() -> BTreeMap<String, String> {
    BTreeMap::from([
        ("rsdeseq2".into(), crate::engines::RSDESEQ2.into()),
        (
            "dependency_lock".into(),
            crate::engines::DEPENDENCY_LOCK_SHA256.into(),
        ),
    ])
}
/// The model one DE or normalisation stage fits: the reference that maps
/// transcripts to genes, the design formula and the contrasts.
#[derive(Clone, Copy)]
pub struct DeModel<'a> {
    pub reference: &'a ReferenceBundle,
    pub design: &'a str,
    pub contrasts: &'a [ContrastSpec],
}

/// The caller admits the metadata plan and native model expansion before use.
pub fn deseq_request_with_plan_checked(
    paths: &ProjectPaths,
    input: &crate::corr::MetadataInputPlan,
    model: DeModel<'_>,
    config: &ProjectConfig,
    stage: &str,
    fence: &Fence<'_>,
) -> Result<AnalysisRequest<DeOptions>> {
    let DeModel {
        reference,
        design,
        contrasts,
    } = model;
    config.validate()?;
    let sample_plan = input.sample_plan_checked(design, contrasts, &config.metadata, fence)?;
    let prepared = metadata::fit_de(&sample_plan, design, contrasts, config, fence)?;
    if let Some(reduced) = config.deseq2.reduced_design_for(stage) {
        prepared.validate_likelihood_ratio(reduced, fence)?;
    }
    let prepared = prepared.contract;
    let samples = prepared.samples.clone();
    fence.poll()?;
    let mut inputs = vec![
        {
            let mut source = input.source().clone();
            source.kind = "SAMPLESHEET".into();
            source
        },
        ManifestArtifact::snapshot_checked("TX2GENE", &reference.tx2gene_path, fence)?,
    ];
    if let Some(annotation) = &reference.gene_annotation_path {
        inputs.push(ManifestArtifact::snapshot_checked(
            "ANNOTATION",
            annotation,
            fence,
        )?);
    }
    for run in sample_plan.samples.iter().flat_map(|sample| &sample.runs) {
        let (abundance, provenance) = crate::abundance::run_paths(&paths.quant_run_dir(run));
        inputs.push(ManifestArtifact::snapshot_checked(
            &format!("ABUNDANCE:{run}"),
            &abundance,
            fence,
        )?);
        inputs.push(ManifestArtifact::snapshot_checked(
            &format!("QUANT_PROVENANCE:{run}"),
            &provenance,
            fence,
        )?);
    }
    let request = StageRequest::new(
        stage,
        crate::deseq2::DE_ALGORITHM_VERSION,
        DeOptions::for_design(
            &config.deseq2,
            contrasts.to_vec(),
            samples,
            &sample_plan,
            prepared,
        ),
    )
    .with_engines(de_engines())
    .with_inputs(metadata::scientific_inputs(&inputs));
    Ok(AnalysisRequest {
        request,
        inputs,
        policy: Some(ObservedConfig::de(config, design)),
        observations: Vec::new(),
    })
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CorrOptions {
    output_contract_version: u32,
    input_contract_version: u32,
    #[serde(default, skip_serializing_if = "is_unversioned")]
    selection_algorithm_version: u32,
    adjust: Adjustment,
    model: Option<String>,
    method: ParsedSpec<CorrelationMethod>,
    geneset: String,
    output: ParsedSpec<OutputMode>,
    modules: Option<ModuleOptions>,
    #[serde(default, with = "crate::design::scientific::optional")]
    design_contract: Option<crate::design::DesignContract>,
}

impl AnalysisRequest<CorrOptions> {
    pub fn correlation_design(&self) -> Option<&crate::design::DesignContract> {
        self.request.parameters.design_contract.as_ref()
    }
    pub fn correlation_selects_genes(&self) -> bool {
        let spec = self.request.parameters.geneset.trim();
        !spec.is_empty() && !spec.eq_ignore_ascii_case("all")
    }
}
fn is_unversioned(version: &u32) -> bool {
    *version == 0
}
#[derive(Debug, Clone, Serialize, Deserialize)]
struct ModuleOptions {
    algorithm_version: u32,
    top: usize,
    minimum: usize,
    /// The default neighbour count is omitted from the request identity.
    #[serde(
        default = "default_module_neighbors",
        skip_serializing_if = "is_default_module_neighbors"
    )]
    neighbors: usize,
    permutations: usize,
    seed: u64,
    pathway_minimum: usize,
    pathway_maximum: Option<usize>,
    /// Absent (and omitted) for connected-component modules.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    communities: Option<f64>,
}
fn default_module_neighbors() -> usize {
    rnaa_storage::config::DEFAULT_MODULE_NEIGHBORS
}

fn is_default_module_neighbors(neighbors: &usize) -> bool {
    *neighbors == default_module_neighbors()
}

#[cfg(test)]
pub(crate) fn correlation_request(
    matrix: &Path,
    sheet: &Path,
    config: &ProjectConfig,
    matrix_bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<AnalysisRequest<CorrOptions>> {
    CorrelationRequestInputs::capture_checked(
        crate::corr::CorrelationInput::Path {
            path: matrix,
            admitted_bytes: matrix_bytes,
        },
        sheet,
        None,
        config,
        None,
        fence,
    )?
    .prepare_checked(config, None, ModelPreparation::Configured, fence)
}

pub(super) fn finish_correlation_request(
    inputs: &[ManifestArtifact],
    design_contract: Option<crate::design::DesignContract>,
    config: &ProjectConfig,
    modules: Option<&CorrModuleConfig>,
) -> Result<AnalysisRequest<CorrOptions>> {
    let geneset = if matches!(
        config.corr.geneset.value(),
        rnaa_storage::model::GeneSet::Genes(_)
    ) {
        "genes:file".to_owned()
    } else {
        config.corr.geneset.as_str().to_owned()
    };
    let request = StageRequest::new(
        "corr",
        crate::corr::correlation_algorithm_version(*config.corr.method.value()),
        CorrOptions {
            output_contract_version: 1,
            input_contract_version: crate::corr::CORRELATION_INPUT_CONTRACT_VERSION,
            selection_algorithm_version: if matches!(
                config.corr.geneset.value(),
                rnaa_storage::model::GeneSet::All
            ) {
                0
            } else {
                crate::corr::GENE_SELECTION_ALGORITHM_VERSION
            },
            adjust: config.corr.adjust,
            model: (config.corr.adjust != Adjustment::None).then(|| config.corr.model.clone()),
            method: config.corr.method.clone(),
            geneset,
            output: config.corr.output.clone(),
            modules: modules.map(|p| ModuleOptions {
                algorithm_version: crate::corr::MODULE_ALGORITHM_VERSION,
                top: p.top_genes,
                minimum: p.min_module_size,
                neighbors: p.neighbors,
                permutations: p.permutations,
                seed: p.seed,
                pathway_minimum: p.pathway_min_size,
                pathway_maximum: p.pathway_max_size,
                communities: p.community_resolution.map(|resolution| resolution.0),
            }),
            design_contract,
        },
    )
    .with_engines(BTreeMap::from([
        ("mincorr".into(), crate::engines::MINCORR_REVISION.into()),
        ("rsfgsea".into(), crate::engines::RSFGSEA.into()),
        ("rsdeseq2_design".into(), crate::engines::RSDESEQ2.into()),
        (
            "dependency_lock".into(),
            crate::engines::DEPENDENCY_LOCK_SHA256.into(),
        ),
    ]))
    .with_inputs(metadata::scientific_inputs(inputs));
    Ok(AnalysisRequest {
        request,
        inputs: inputs.to_vec(),
        policy: Some(ObservedConfig::corr(config)),
        observations: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mincorr_methods_use_the_expected_scientific_request_versions() -> Result<()> {
        let mut config = ProjectConfig::default();
        for (method, version, previous_version) in [
            ("spearman", 11, 11),
            ("kendall", 11, 11),
            ("HellCor", 13, 12),
            ("gaussian-rank", 13, 11),
            ("dcor", 13, 11),
            ("xi", 13, 11),
        ] {
            config.corr.method = method.parse()?;
            let current = finish_correlation_request(&[], None, &config, None)?.request;
            assert_eq!(current.algorithm_version, version);
            let mut previous = current.clone();
            previous.algorithm_version = previous_version;
            assert_eq!(
                current.digest()? == previous.digest()?,
                version == previous_version,
                "{method}"
            );
        }
        Ok(())
    }

    #[test]
    fn selection_revision_invalidates_filtered_history_and_preserves_all_and_resource_reuse()
    -> Result<()> {
        let root = tempfile::tempdir()?;
        let matrix = root.path().join("matrix.tsv");
        let sheet = root.path().join("samples.tsv");
        fs::write(&matrix, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
        fs::write(&sheet, "sample_id\nA\nB\n")?;
        let mut config = ProjectConfig::default();
        config.corr.adjust = rnaa_storage::config::Adjustment::None;
        for selection in ["all", "topvar:2"] {
            config.corr.geneset = selection.parse().unwrap();
            let current = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
            let mut old = serde_json::to_value(&current.request)?;
            let removed = old["parameters"]
                .as_object_mut()
                .unwrap()
                .remove("selection_algorithm_version");
            assert_eq!(removed.is_some(), selection != "all");
            let old: StageRequest<CorrOptions> = serde_json::from_value(old)?;
            assert_eq!(
                old.digest()? == current.request.digest()?,
                selection == "all"
            );
            config.resources.memory_mb += 1;
            let operational = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
            assert_eq!(operational.request.digest()?, current.request.digest()?);
        }
        let genes = root.path().join("genes.txt");
        fs::write(&genes, "g1\ng2\n")?;
        config.corr.geneset = format!(" genes: {} ", genes.display()).parse()?;
        let first = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
        assert!(
            first
                .inputs
                .iter()
                .any(|input| input.kind == "GENE_SELECTION")
        );
        fs::write(&genes, "g1\ng3\n")?;
        let changed = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
        assert_ne!(first.request.digest()?, changed.request.digest()?);
        Ok(())
    }

    #[test]
    fn exact_matrix_requests_match_normal_requests_and_reject_size_changes() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let matrix = temp.path().join("matrix.tsv");
        let sheet = temp.path().join("samples.tsv");
        fs::write(&matrix, b"gene_id\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\n")?;
        fs::write(
            &sheet,
            b"sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n",
        )?;
        let mut config = ProjectConfig::default();
        config.corr.model = "~ condition".into();
        config.corr.method = "SPEARMAN".parse()?;
        config.corr.output = " edges:topk=5 ".parse()?;
        let admitted = fs::metadata(&matrix)?.len();
        for adjust in ["residualize", "none"] {
            config.corr.adjust = if adjust == "none" {
                rnaa_storage::config::Adjustment::None
            } else {
                rnaa_storage::config::Adjustment::Residualize
            };
            let ordinary = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
            let exact =
                correlation_request(&matrix, &sheet, &config, Some(admitted), &Fence::never())?;
            assert_eq!(ordinary.request.digest()?, exact.request.digest()?);
            let mut saved = serde_json::to_value(&exact.request)?;
            assert_eq!(saved["parameters"]["method"], "SPEARMAN");
            assert_eq!(saved["parameters"]["output"], " edges:topk=5 ");
            let decoded: StageRequest<CorrOptions> = serde_json::from_value(saved.clone())?;
            assert_eq!(decoded.digest()?, exact.request.digest()?);
            saved["parameters"]["output"] = "edges:topk=0".into();
            assert!(serde_json::from_value::<StageRequest<CorrOptions>>(saved).is_err());
            assert!(
                correlation_request(
                    &matrix,
                    &sheet,
                    &config,
                    Some(admitted - 1),
                    &Fence::never()
                )
                .is_err()
            );
            let original = fs::read(&matrix)?;
            fs::write(&matrix, [original.as_slice(), b"extra"].concat())?;
            assert!(
                correlation_request(&matrix, &sheet, &config, Some(admitted), &Fence::never())
                    .is_err()
            );
            fs::write(&matrix, original)?;
        }
        Ok(())
    }
}
