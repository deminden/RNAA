//! Capture scalar source bounds before admitting correlation model construction.
use super::*;
use crate::corr::{CorrelationModelInputPlan, CorrelationModelPreparationPlan};
use crate::matrix_source::MatrixSource;
use anyhow::Context;
use std::io::BufReader;

#[derive(Debug, Clone, serde::Serialize)]
pub struct CorrelationRequestInputs {
    inputs: Vec<ManifestArtifact>,
    model: Option<CorrelationModelInputPlan>,
    configuration: String,
}
/// The matrix to correlate: its path, admitted size and, when converted, the
/// pinned read source.
struct MatrixInput<'a, 'b> {
    path: &'a Path,
    bytes: Option<u64>,
    source: Option<MatrixSource<'b>>,
}

impl CorrelationRequestInputs {
    pub fn capture_checked(
        matrix: &Path,
        sheet: &Path,
        annotation: Option<&Path>,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        matrix_bytes: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::capture_with_source(
            MatrixInput {
                path: matrix,
                bytes: matrix_bytes,
                source: None,
            },
            sheet,
            annotation,
            config,
            modules,
            check,
        )
    }
    pub fn capture_read_source_checked(
        source: MatrixSource<'_>,
        sheet: &Path,
        annotation: Option<&Path>,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let identity = source.identity();
        Self::capture_with_source(
            MatrixInput {
                path: Path::new(&identity.path),
                bytes: Some(identity.bytes),
                source: Some(source),
            },
            sheet,
            annotation,
            config,
            modules,
            check,
        )
    }
    fn capture_with_source(
        matrix: MatrixInput<'_, '_>,
        sheet: &Path,
        annotation: Option<&Path>,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let MatrixInput {
            path: matrix,
            bytes: matrix_bytes,
            source,
        } = matrix;
        config.validate()?;
        let model = if config.corr.adjust == "residualize" {
            crate::design::CorrelationModelLimits::from_config(&config.corr)?
                .validate_source(&config.corr.model)?;
            Some(if let Some(source) = source {
                crate::corr::preflight_model_inputs_read_source_checked(source, sheet, check)?
            } else {
                crate::corr::preflight_model_inputs_checked(matrix, sheet, matrix_bytes, check)?
            })
        } else if config.corr.adjust == "none" {
            None
        } else {
            bail!(
                "unsupported matrix adjustment '{}'; expected none or residualize",
                config.corr.adjust
            );
        };
        let (matrix, sheet) = if let Some(plan) = &model {
            (plan.matrix_input().clone(), plan.metadata_input().clone())
        } else {
            (
                if let Some(source) = source {
                    source.verify(check)?;
                    source.identity()
                } else {
                    ManifestArtifact::snapshot_inspected_checked(
                        "MATRIX",
                        matrix,
                        matrix_bytes,
                        |_| Ok(()),
                        check,
                    )?
                },
                ManifestArtifact::snapshot_checked("METADATA", sheet, check)?,
            )
        };
        let mut inputs = vec![matrix, sheet];
        if let Some(path) = annotation {
            inputs.push(ManifestArtifact::snapshot_checked(
                "ANNOTATION",
                path,
                check,
            )?);
        }
        if let Some(path) = config.corr.geneset.trim().strip_prefix("genes:") {
            inputs.push(ManifestArtifact::snapshot_checked(
                "GENE_SELECTION",
                Path::new(path.trim()),
                check,
            )?);
        }
        if let Some(module) = modules {
            module.validate()?;
            inputs.push(ManifestArtifact::snapshot_checked(
                "PATHWAYS",
                &module.gmt_path,
                check,
            )?);
        }
        Ok(Self {
            inputs,
            model,
            configuration: Self::configuration(config, modules, check)?,
        })
    }
    fn configuration(
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<String> {
        let modules = modules
            .map(|m| {
                let base = (
                    &m.gmt_path,
                    m.top_genes,
                    m.min_module_size,
                    m.neighbors,
                    m.permutations,
                    m.seed,
                    m.pathway_min_size,
                    m.pathway_max_size,
                );
                // Without community detection the observation is unchanged.
                match m.community_resolution {
                    None => serde_json::to_value(base),
                    Some(resolution) => serde_json::to_value((base, resolution)),
                }
            })
            .transpose()?;
        Ok(rnaa_core::util::json_pretty_encoding_checked(&(config, modules), check)?.sha256)
    }
    fn verify_configuration(
        &self,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        if Self::configuration(config, modules, check)? != self.configuration {
            bail!("correlation settings changed after input capture");
        }
        Ok(())
    }
    pub fn model_inputs(&self) -> Option<&CorrelationModelInputPlan> {
        self.model.as_ref()
    }
    pub fn inputs(&self) -> &[ManifestArtifact] {
        &self.inputs
    }
    pub fn prepare_checked(
        &self,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        preparation: Option<&CorrelationModelPreparationPlan>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        self.prepare_with_source(config, modules, preparation, None, check)
    }
    pub fn prepare_read_source_checked(
        &self,
        source: MatrixSource<'_>,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        preparation: Option<&CorrelationModelPreparationPlan>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        let expected = self
            .inputs
            .iter()
            .find(|input| input.kind == "MATRIX")
            .context("correlation matrix witness missing")?;
        if source.identity() != *expected {
            bail!("correlation read source differs from its scientific matrix witness");
        }
        self.prepare_with_source(config, modules, preparation, Some(source), check)
    }
    fn prepare_with_source(
        &self,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        preparation: Option<&CorrelationModelPreparationPlan>,
        source: Option<MatrixSource<'_>>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        self.verify_configuration(config, modules, check)?;
        let design = if let Some(inputs) = &self.model {
            let prepared = if let Some(plan) = preparation {
                if inputs != plan.input_plan() {
                    bail!("correlation preparation belongs to different inputs");
                }
                if let Some(source) = source {
                    plan.prepare_read_source_checked(
                        source,
                        &config.corr.model,
                        &config.metadata,
                        check,
                    )?
                } else {
                    plan.prepare_checked(&config.corr.model, &config.metadata, check)?
                }
            } else {
                let limits = crate::design::CorrelationModelLimits::from_config(&config.corr)?;
                if let Some(source) = source {
                    crate::corr::prepare_residualization_read_source_with_plan_checked(
                        inputs,
                        source,
                        &config.corr.model,
                        &config.metadata,
                        limits,
                        check,
                    )?
                } else {
                    crate::corr::prepare_residualization_with_plan_checked(
                        inputs,
                        &config.corr.model,
                        &config.metadata,
                        limits,
                        check,
                    )?
                }
            };
            Some(prepared.contract.scientific())
        } else {
            None
        };
        if let Some(source) = source {
            source.verify(check)?;
        }
        super::finish_correlation_request(&self.inputs, design, config, modules)
    }

    /// A small cache proof can transplant a previously sealed model only when
    /// its exact consumed sources, schema, algorithms and scientific options match.
    /// The caller must subsequently verify the committed generation and outputs.
    /// No native model is built here; caller owns this bounded decode's allowance.
    pub fn cached_request_checked(
        &self,
        witness: &ManifestArtifact,
        maximum: u64,
        config: &ProjectConfig,
        modules: Option<&ModuleGseaParams>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<AnalysisRequest<CorrOptions>>> {
        self.verify_configuration(config, modules, check)?;
        if witness.bytes > maximum {
            return Ok(None);
        }
        #[derive(Deserialize)]
        struct Cached {
            schema_version: u32,
            request_sha256: String,
            request: StageRequest<CorrOptions>,
            input_witnesses: Vec<ManifestArtifact>,
            configuration_observation: Option<ObservedConfig>,
        }
        let mut reader = BufReader::with_capacity(64 * 1024, witness.reader_checked(check)?);
        let cached: Cached = match serde_json::from_reader(&mut reader) {
            Ok(value) => value,
            Err(_) => return Ok(None),
        };
        reader.into_inner().finish()?;
        if cached.schema_version != 1
            || cached.request.digest()? != cached.request_sha256
            || cached.request.parameters.input_contract_version
                != crate::corr::CORRELATION_INPUT_CONTRACT_VERSION
        {
            return Ok(None);
        }
        if self.model.is_some() {
            let Some(ObservedConfig::Corr { schema, .. }) = &cached.configuration_observation
            else {
                return Ok(None);
            };
            if schema != &config.metadata {
                return Ok(None);
            }
            for role in ["MATRIX", "METADATA"] {
                let current = self
                    .inputs
                    .iter()
                    .find(|input| input.kind == role)
                    .context("model source missing")?;
                let mut previous = cached
                    .input_witnesses
                    .iter()
                    .filter(|input| input.kind == role);
                let Some(old) = previous.next() else {
                    return Ok(None);
                };
                if previous.next().is_some()
                    || old.checksum_type != current.checksum_type
                    || old.checksum != current.checksum
                    || old.bytes != current.bytes
                {
                    return Ok(None);
                }
            }
        }
        let mut old = cached.request;
        let design = old.parameters.design_contract.take();
        if self.model.is_some() != design.is_some() {
            return Ok(None);
        }
        old.dependencies.clear();
        let mut request = super::finish_correlation_request(&self.inputs, None, config, modules)?;
        if old.digest()? != request.request.digest()? {
            return Ok(None);
        }
        request.request.parameters.design_contract = design;
        Ok(Some(request))
    }
}
