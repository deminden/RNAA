//! Capture scalar source bounds before admitting correlation model construction.
use super::*;
use crate::corr::{CorrelationInput, CorrelationModelInputPlan, CorrelationModelPreparationPlan};
use crate::design::CorrelationModelLimits;

pub enum ModelPreparation<'a> {
    Configured,
    Planned(&'a CorrelationModelPreparationPlan),
    Limited(CorrelationModelLimits),
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct CorrelationRequestInputs {
    inputs: Vec<ManifestArtifact>,
    model: Option<CorrelationModelInputPlan>,
    configuration: String,
}

impl CorrelationRequestInputs {
    pub fn capture_checked<'a>(
        matrix: impl Into<CorrelationInput<'a>>,
        sheet: &Path,
        annotation: Option<&Path>,
        config: &ProjectConfig,
        modules: Option<&CorrModuleConfig>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        config.validate()?;
        let matrix = matrix.into();
        let (matrix, sheet, model) =
            if config.corr.adjust == rnaa_storage::config::Adjustment::Residualize {
                let plan = crate::corr::preflight_model_inputs(matrix, sheet, fence)?;
                (
                    plan.matrix_input().clone(),
                    plan.metadata_input().clone(),
                    Some(plan),
                )
            } else {
                let known = matches!(&matrix, CorrelationInput::Verified(_));
                let mut matrix = matrix.into_witness("MATRIX", fence)?;
                if matrix.kind != "MATRIX" {
                    matrix.kind = "MATRIX".into();
                }
                if known {
                    matrix.require_current(
                        fence,
                        "correlation matrix changed after metadata preparation",
                    )?;
                }
                (
                    matrix,
                    ManifestArtifact::snapshot_checked("METADATA", sheet, fence)?,
                    None,
                )
            };
        let mut inputs = vec![matrix, sheet];
        if let Some(path) = annotation {
            inputs.push(ManifestArtifact::snapshot_checked(
                "ANNOTATION",
                path,
                fence,
            )?);
        }
        if let rnaa_storage::model::GeneSet::Genes(path) = config.corr.geneset.value() {
            inputs.push(ManifestArtifact::snapshot_checked(
                "GENE_SELECTION",
                path,
                fence,
            )?);
        }
        if let Some(module) = modules {
            module.validate()?;
            inputs.push(ManifestArtifact::snapshot_checked(
                "PATHWAYS",
                &module.gmt_path,
                fence,
            )?);
        }
        Ok(Self {
            inputs,
            model,
            configuration: Self::configuration(config, modules, fence)?,
        })
    }
    fn configuration(
        config: &ProjectConfig,
        modules: Option<&CorrModuleConfig>,
        fence: &Fence<'_>,
    ) -> Result<String> {
        Ok(rnaa_storage::util::json_pretty_encoding_checked(&(config, modules), fence)?.sha256)
    }
    fn verify_configuration(
        &self,
        config: &ProjectConfig,
        modules: Option<&CorrModuleConfig>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        if Self::configuration(config, modules, fence)? != self.configuration {
            return Err(Condition::InputChanged
                .with_message("correlation settings changed after input capture"));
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
        modules: Option<&CorrModuleConfig>,
        preparation: ModelPreparation<'_>,
        fence: &Fence<'_>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        self.verify_configuration(config, modules, fence)?;
        let design = if let Some(inputs) = &self.model {
            let limits = match preparation {
                ModelPreparation::Planned(plan) => {
                    if inputs != plan.input_plan() {
                        bail!("correlation preparation belongs to different inputs");
                    }
                    plan.admitted_limits(&config.corr.model, &config.metadata, fence)?
                }
                ModelPreparation::Limited(limits) => limits,
                ModelPreparation::Configured => {
                    CorrelationModelLimits::from_mebibytes(config.corr.max_memory_mb)?
                }
            };
            let prepared = crate::corr::prepare_residualization(
                inputs,
                &config.corr.model,
                &config.metadata,
                limits,
                fence,
            )?;
            Some(prepared.contract)
        } else {
            None
        };
        super::finish_correlation_request(&self.inputs, design, config, modules)
    }

    /// A small cache proof can transplant a previously sealed model only when
    /// its exact consumed sources, schema, algorithms and scientific options match.
    /// The caller must subsequently verify the committed generation and outputs.
    /// Return the original descriptor request for exact comparison after binding
    /// the current dependencies. The caller admits the bounded decode.
    pub fn cached_request_checked(
        &self,
        witness: &ManifestArtifact,
        maximum: u64,
        config: &ProjectConfig,
        modules: Option<&CorrModuleConfig>,
        fence: &Fence<'_>,
    ) -> Result<Option<(AnalysisRequest<CorrOptions>, serde_json::Value)>> {
        self.verify_configuration(config, modules, fence)?;
        if witness.bytes > maximum {
            return Ok(None);
        }
        #[derive(Deserialize)]
        struct Cached {
            schema_version: u32,
            request_sha256: String,
            request: serde_json::Value,
            input_witnesses: Vec<ManifestArtifact>,
            configuration_observation: Option<ObservedConfig>,
        }
        let Some(cached) = witness.read_json_checked::<Cached>(fence)? else {
            return Ok(None);
        };
        let Ok(mut old) = StageRequest::<CorrOptions>::deserialize(&cached.request) else {
            return Ok(None);
        };
        if cached.schema_version != 1
            || old.digest()? != cached.request_sha256
            || old.parameters.input_contract_version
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
                let current = required_input(&self.inputs, role)?;
                let previous = cached
                    .input_witnesses
                    .iter()
                    .filter(|input| input.kind == role);
                if rnaa_runtime::exactly_one(previous).is_none_or(|old| !old.same_content(current))
                {
                    return Ok(None);
                }
            }
        }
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
        Ok(Some((request, cached.request)))
    }
}
