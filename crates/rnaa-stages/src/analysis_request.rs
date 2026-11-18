//! Cohort-stage requests captured before fitting and verified before publication.
use crate::corr::ModuleGseaParams;
use anyhow::{Result, bail};
use rnaa_core::config::ProjectConfig;
use rnaa_core::fingerprint::{InputIdentity, StageRequest};
use rnaa_core::{ContrastSpec, ManifestArtifact, ProjectPaths, ReferenceBundle, StageManifest};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
mod correlation_inputs;
mod frozen;
mod metadata;
mod producer;
pub use producer::DeProducerDescriptor;
mod policy;
mod publication;
mod reused_metadata;
pub use correlation_inputs::CorrelationRequestInputs;
pub use frozen::{FrozenAnalysisRequest, FrozenCorrelationRequest};
#[cfg(test)]
mod lifecycle_tests;
use policy::ObservedConfig;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnalysisRequest<P> {
    pub request: StageRequest<P>,
    pub inputs: Vec<ManifestArtifact>,
    policy: Option<ObservedConfig>,
    observations: Vec<ManifestArtifact>,
}
impl<P> AnalysisRequest<P> {
    /// Mutable source observations fence this attempt but are not retained inputs.
    pub fn observe_input(&mut self, input: ManifestArtifact) {
        self.observations.push(input);
    }
}
impl<P> AnalysisRequest<P> {
    pub fn relocate_input(&mut self, role: &str, path: &Path) -> Result<()> {
        let matches = self
            .inputs
            .iter()
            .enumerate()
            .filter(|(_, input)| input.kind == role)
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        if matches.len() != 1 {
            bail!("relocation requires one unambiguous input role '{role}'");
        }
        let replacement = ManifestArtifact::snapshot(role, path)?;
        let index = matches[0];
        if InputIdentity::from(&replacement) != InputIdentity::from(&self.inputs[index]) {
            bail!("frozen input changed while relocating '{role}'");
        }
        self.inputs[index] = replacement;
        Ok(())
    }
    pub fn verify_inputs(&self) -> Result<()> {
        self.verify_inputs_checked(&|| Ok(()))
    }
    pub fn verify_inputs_checked(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        check()?;
        for input in self.inputs.iter().chain(&self.observations) {
            if !input.matches_file_checked(check)? {
                bail!("analysis input changed during computation: {}", input.path);
            }
        }
        Ok(())
    }
}
impl<P: Serialize> AnalysisRequest<P> {
    pub fn matches_descriptor(&self, path: &Path) -> Result<bool> {
        self.matches_descriptor_checked(path, None, &|| Ok(()))
    }
    pub fn matches_descriptor_checked(
        &self,
        path: &Path,
        maximum: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<bool> {
        let Some(value) = read_scoped_json::<serde_json::Value>(path, maximum, check)? else {
            return Ok(false);
        };
        Ok(value["schema_version"] == 1
            && value["request_sha256"] == self.request.digest()?
            && value["request"] == serde_json::to_value(&self.request)?)
    }

    pub fn matches(
        &self,
        path: &Path,
        stage: &str,
        id: &str,
        required: &[PathBuf],
    ) -> Result<bool> {
        self.matches_checked(path, stage, id, required, None, &|| Ok(()))
    }
    pub fn matches_checked(
        &self,
        path: &Path,
        stage: &str,
        id: &str,
        required: &[PathBuf],
        maximum: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<bool> {
        let Some(manifest) = read_scoped_json::<StageManifest>(path, maximum, check)? else {
            return Ok(false);
        };
        if !required
            .iter()
            .filter(|output| output.as_path() != path)
            .all(|output| {
                manifest
                    .output_artifacts
                    .iter()
                    .any(|artifact| Path::new(&artifact.path) == output)
            })
        {
            return Ok(false);
        }
        Ok(manifest.stage == stage
            && manifest.id == id
            && manifest.records_request(&self.request, &self.request.digest()?)?
            // Physical input paths may belong to a previous immutable generation.
            // The typed request already binds exact roles, names, hashes and sizes.
            && self.inputs.iter().map(|input|input.matches_file_checked(check)).collect::<Result<Vec<_>>>()?.into_iter().all(|valid| valid)
            && manifest.verify_local_artifacts_checked(check)?)
    }
}

fn read_scoped_json<T: serde::de::DeserializeOwned>(
    path: &Path,
    maximum: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<T>> {
    let Some(maximum) = maximum else {
        return Ok(fs::read(path)
            .ok()
            .and_then(|bytes| serde_json::from_slice(&bytes).ok()));
    };
    check()?;
    let bytes = match fs::metadata(path) {
        Ok(meta) if meta.is_file() => meta.len(),
        Ok(_) => return Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error.into()),
    };
    if bytes > maximum {
        bail!("analysis reuse JSON exceeds its admitted byte limit");
    }
    let witness =
        ManifestArtifact::snapshot_exact_checked("ANALYSIS_REUSE_JSON", path, bytes, check)?;
    let mut input = std::io::BufReader::with_capacity(64 * 1024, witness.reader_checked(check)?);
    let value = match serde_json::from_reader(&mut input) {
        Ok(value) => value,
        Err(_) => return Ok(None),
    };
    input.into_inner().finish()?;
    Ok(Some(value))
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeOptions {
    #[serde(default, skip_serializing_if = "is_zero")]
    input_contract_version: u32,
    #[serde(default, skip_serializing_if = "is_zero")]
    output_contract_version: u32,
    design: String,
    transform: String,
    counts_from_abundance: String,
    contrasts: Vec<ContrastSpec>,
    samples: Vec<String>,
    sample_plan: rnaa_core::sample_plan::SampleMembershipPlan,
    design_contract: crate::design::ScientificDesign,
}
fn is_zero(value: &u32) -> bool {
    *value == 0
}
/// The model one DE or normalisation stage fits: the reference that maps
/// transcripts to genes, the design formula and the contrasts.
#[derive(Clone, Copy)]
pub struct DeModel<'a> {
    pub reference: &'a ReferenceBundle,
    pub design: &'a str,
    pub contrasts: &'a [ContrastSpec],
}

pub fn deseq_request(
    paths: &ProjectPaths,
    sheet: &Path,
    model: DeModel<'_>,
    config: &ProjectConfig,
    stage: &str,
) -> Result<AnalysisRequest<DeOptions>> {
    let input = crate::corr::MetadataInputPlan::capture_checked(sheet, None, &|| Ok(()))?;
    deseq_request_with_plan_checked(paths, &input, model, config, stage, &|| Ok(()))
}

/// The caller admits the metadata plan and native model expansion before use.
pub fn deseq_request_with_plan_checked(
    paths: &ProjectPaths,
    input: &crate::corr::MetadataInputPlan,
    model: DeModel<'_>,
    config: &ProjectConfig,
    stage: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<AnalysisRequest<DeOptions>> {
    let DeModel {
        reference,
        design,
        contrasts,
    } = model;
    config.validate()?;
    let mut inputs = vec![
        {
            let mut source = input.source().clone();
            source.kind = "SAMPLESHEET".into();
            source
        },
        ManifestArtifact::snapshot_checked("TX2GENE", &reference.tx2gene_path, check)?,
    ];
    if let Some(annotation) = &reference.gene_annotation_path {
        inputs.push(ManifestArtifact::snapshot_checked(
            "ANNOTATION",
            annotation,
            check,
        )?);
    }
    let sample_plan = input.sample_plan_checked(design, contrasts, &config.metadata, check)?;
    let (headers, rows) = sample_plan.model_table_checked(check)?;
    check()?;
    let prepared = crate::design::PreparedDesign::new(
        &headers,
        &rows,
        &sample_plan.sample_ids(),
        design,
        &config.metadata,
        contrasts,
        crate::design::Purpose::DifferentialExpression,
    )?
    .contract
    .scientific();
    drop(rows);
    drop(headers);
    check()?;
    let samples = sample_plan.sample_ids();
    for run in sample_plan.samples.iter().flat_map(|sample| &sample.runs) {
        inputs.push(ManifestArtifact::snapshot_checked(
            &format!("ABUNDANCE:{run}"),
            &crate::abundance::path_for_run(&paths.quant_run_dir(run, &config.quant.engine)),
            check,
        )?);
        let dir = paths.quant_run_dir(run, &config.quant.engine);
        let provenance = if dir.join("rnaa_quant_import.json").exists() {
            dir.join("rnaa_quant_import.json")
        } else {
            dir.join("rnaa_quant_manifest.json")
        };
        inputs.push(ManifestArtifact::snapshot_checked(
            &format!("QUANT_PROVENANCE:{run}"),
            &provenance,
            check,
        )?);
    }
    let request = StageRequest {
        schema_version: 1,
        stage: stage.into(),
        algorithm_version: crate::deseq2::DE_ALGORITHM_VERSION,
        engines: BTreeMap::from([
            ("rsdeseq2".into(), crate::engines::RSDESEQ2.into()),
            (
                "dependency_lock".into(),
                crate::engines::DEPENDENCY_LOCK_SHA256.into(),
            ),
        ]),
        parameters: DeOptions {
            input_contract_version: 1,
            output_contract_version: 2,
            design: design.into(),
            transform: config.deseq2.transform.clone(),
            counts_from_abundance: config.deseq2.counts_from_abundance.clone(),
            contrasts: contrasts.to_vec(),
            samples,
            sample_plan: sample_plan.membership(),
            design_contract: prepared,
        },
        inputs: metadata::scientific_inputs(&inputs),
        dependencies: BTreeMap::new(),
    };
    Ok(AnalysisRequest {
        request,
        inputs,
        policy: Some(ObservedConfig::de(config, design)),
        observations: Vec::new(),
    })
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CorrOptions {
    #[serde(default, skip_serializing_if = "is_unversioned")]
    output_contract_version: u32,
    #[serde(default, skip_serializing_if = "is_unversioned")]
    input_contract_version: u32,
    #[serde(default, skip_serializing_if = "is_unversioned")]
    selection_algorithm_version: u32,
    adjust: String,
    model: Option<String>,
    method: String,
    geneset: String,
    output: String,
    modules: Option<ModuleOptions>,
    design_contract: Option<crate::design::ScientificDesign>,
}

impl AnalysisRequest<CorrOptions> {
    pub fn correlation_design(&self) -> Option<&crate::design::ScientificDesign> {
        self.request.parameters.design_contract.as_ref()
    }
    pub fn correlation_selects_genes(&self) -> bool {
        crate::corr::GeneSelectionPlan::needed(&self.request.parameters.geneset)
    }
}
fn is_unversioned(version: &u32) -> bool {
    *version == 0
}
#[derive(Debug, Clone, Serialize, Deserialize)]
struct ModuleOptions {
    #[serde(default)]
    algorithm_version: u32,
    top: usize,
    minimum: usize,
    /// Absent in requests made before the neighbour count was configurable;
    /// omitted when it is the old fixed value so their digests are unchanged.
    #[serde(
        default = "default_module_neighbors",
        skip_serializing_if = "is_default_module_neighbors"
    )]
    neighbors: usize,
    permutations: usize,
    seed: u64,
    #[serde(default)]
    pathway_minimum: usize,
    pathway_maximum: Option<usize>,
    /// Absent (and omitted) for connected-component modules.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    communities: Option<f64>,
}
fn default_module_neighbors() -> usize {
    crate::corr::DEFAULT_MODULE_NEIGHBORS
}

fn is_default_module_neighbors(neighbors: &usize) -> bool {
    *neighbors == crate::corr::DEFAULT_MODULE_NEIGHBORS
}

pub fn correlation_request(
    matrix: &Path,
    sheet: &Path,
    annotation: Option<&Path>,
    config: &ProjectConfig,
    modules: Option<&ModuleGseaParams>,
) -> Result<AnalysisRequest<CorrOptions>> {
    correlation_request_inner(matrix, sheet, annotation, config, modules, None, &|| Ok(()))
}

/// Reconstruct a request without reading beyond the matrix size admitted by the caller.
pub fn correlation_request_exact(
    matrix: &Path,
    sheet: &Path,
    annotation: Option<&Path>,
    config: &ProjectConfig,
    modules: Option<&ModuleGseaParams>,
    matrix_bytes: u64,
) -> Result<AnalysisRequest<CorrOptions>> {
    correlation_request_inner(
        matrix,
        sheet,
        annotation,
        config,
        modules,
        Some(matrix_bytes),
        &|| Ok(()),
    )
}

/// Capture input witnesses before decoding and verify the consumed model inputs.
pub fn correlation_request_checked(
    matrix: &Path,
    sheet: &Path,
    annotation: Option<&Path>,
    config: &ProjectConfig,
    modules: Option<&ModuleGseaParams>,
    matrix_bytes: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<AnalysisRequest<CorrOptions>> {
    correlation_request_inner(
        matrix,
        sheet,
        annotation,
        config,
        modules,
        matrix_bytes,
        check,
    )
}

fn correlation_request_inner(
    matrix: &Path,
    sheet: &Path,
    annotation: Option<&Path>,
    config: &ProjectConfig,
    modules: Option<&ModuleGseaParams>,
    matrix_bytes: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<AnalysisRequest<CorrOptions>> {
    CorrelationRequestInputs::capture_checked(
        matrix,
        sheet,
        annotation,
        config,
        modules,
        matrix_bytes,
        check,
    )?
    .prepare_checked(config, modules, None, check)
}

pub(super) fn finish_correlation_request(
    inputs: &[ManifestArtifact],
    design_contract: Option<crate::design::ScientificDesign>,
    config: &ProjectConfig,
    modules: Option<&ModuleGseaParams>,
) -> Result<AnalysisRequest<CorrOptions>> {
    let geneset = if config.corr.geneset.trim().starts_with("genes:") {
        "genes:file".to_owned()
    } else {
        config.corr.geneset.clone()
    };
    let request = StageRequest {
        schema_version: 1,
        stage: "corr".into(),
        algorithm_version: crate::corr::CORRELATION_ALGORITHM_VERSION,
        engines: BTreeMap::from([
            ("mincorr".into(), crate::engines::MINCORR_REVISION.into()),
            ("rsfgsea".into(), crate::engines::RSFGSEA.into()),
            ("rsdeseq2_design".into(), crate::engines::RSDESEQ2.into()),
            (
                "dependency_lock".into(),
                crate::engines::DEPENDENCY_LOCK_SHA256.into(),
            ),
        ]),
        parameters: CorrOptions {
            output_contract_version: 1,
            input_contract_version: crate::corr::CORRELATION_INPUT_CONTRACT_VERSION,
            selection_algorithm_version: if crate::corr::GeneSelectionPlan::needed(
                &config.corr.geneset,
            ) {
                crate::corr::GENE_SELECTION_ALGORITHM_VERSION
            } else {
                0
            },
            adjust: config.corr.adjust.clone(),
            model: (config.corr.adjust != "none").then(|| config.corr.model.clone()),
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
        inputs: metadata::scientific_inputs(inputs),
        dependencies: BTreeMap::new(),
    };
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
    use rnaa_core::util::write_json_pretty;

    #[test]
    fn selection_revision_invalidates_filtered_history_and_preserves_all_and_resource_reuse()
    -> Result<()> {
        let root = tempfile::tempdir()?;
        let matrix = root.path().join("matrix.tsv");
        let sheet = root.path().join("samples.tsv");
        fs::write(&matrix, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
        fs::write(&sheet, "sample_id\nA\nB\n")?;
        let mut config = ProjectConfig::default();
        config.corr.adjust = "none".into();
        for selection in ["all", "topvar:2"] {
            config.corr.geneset = selection.into();
            let current = correlation_request(&matrix, &sheet, None, &config, None)?;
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
            let operational = correlation_request(&matrix, &sheet, None, &config, None)?;
            assert_eq!(operational.request.digest()?, current.request.digest()?);
        }
        let genes = root.path().join("genes.txt");
        fs::write(&genes, "g1\ng2\n")?;
        config.corr.geneset = format!(" genes: {} ", genes.display());
        let first = correlation_request(&matrix, &sheet, None, &config, None)?;
        assert!(
            first
                .inputs
                .iter()
                .any(|input| input.kind == "GENE_SELECTION")
        );
        fs::write(&genes, "g1\ng3\n")?;
        let changed = correlation_request(&matrix, &sheet, None, &config, None)?;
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
        let admitted = fs::metadata(&matrix)?.len();
        for adjust in ["residualize", "none"] {
            config.corr.adjust = adjust.into();
            let ordinary = correlation_request(&matrix, &sheet, None, &config, None)?;
            let exact = correlation_request_exact(&matrix, &sheet, None, &config, None, admitted)?;
            assert_eq!(ordinary.request.digest()?, exact.request.digest()?);
            assert!(
                correlation_request_exact(&matrix, &sheet, None, &config, None, admitted - 1)
                    .is_err()
            );
            let original = fs::read(&matrix)?;
            fs::write(&matrix, [original.as_slice(), b"extra"].concat())?;
            assert!(
                correlation_request_exact(&matrix, &sheet, None, &config, None, admitted).is_err()
            );
            fs::write(&matrix, original)?;
        }
        Ok(())
    }
    #[test]
    fn manifests_require_complete_output_coverage_and_unchanged_inputs() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let source = temp.path().join("source");
        let output = temp.path().join("output");
        let manifest_path = temp.path().join("manifest.json");
        let descriptor = temp.path().join("request.json");
        fs::write(&source, b"source")?;
        fs::write(&output, b"result")?;
        let inputs = vec![ManifestArtifact::snapshot("MATRIX", &source)?];
        let plan = AnalysisRequest {
            request: StageRequest {
                schema_version: 1,
                stage: "corr".into(),
                algorithm_version: 2,
                engines: BTreeMap::new(),
                parameters: true,
                inputs: inputs.iter().map(InputIdentity::from).collect(),
                dependencies: BTreeMap::new(),
            },
            inputs,
            policy: None,
            observations: Vec::new(),
        };
        write_json_pretty(
            &manifest_path,
            &StageManifest {
                schema_version: 1,
                stage: "corr".into(),
                id: "project".into(),
                started_at: String::new(),
                finished_at: String::new(),
                parameters: serde_json::json!({}),
                tool_versions: BTreeMap::new(),
                input_artifacts: vec![],
                output_artifacts: vec![],
                notes: vec![],
            },
        )?;
        let required = vec![output.clone(), manifest_path.clone()];
        plan.seal(&manifest_path, &required)?;
        plan.write_descriptor(&descriptor)?;
        assert!(plan.matches(&manifest_path, "corr", "project", &required)?);
        assert!(plan.matches_descriptor(&descriptor)?);
        let missing = temp.path().join("unlisted");
        fs::write(&missing, b"unlisted")?;
        let mut expanded = required.clone();
        expanded.push(missing);
        assert!(!plan.matches(&manifest_path, "corr", "project", &expanded)?);
        fs::write(&descriptor, b"{partial")?;
        assert!(!plan.matches_descriptor(&descriptor)?);
        fs::write(&source, b"edited")?;
        assert!(!plan.matches(&manifest_path, "corr", "project", &required)?);
        assert!(plan.seal(&manifest_path, &required).is_err());
        Ok(())
    }
}
