//! Admit input planning/native fitting, then evict models before later waits.
use super::corr_metadata::{SMALL_JSON, SMALL_MATRIX_BYTES, small_limits};
use super::currency::AnalysisCurrency;
use super::inputs::{CorrelationConfigSize, admission_process_overhead};
use super::reuse::{PreparedCandidate, ReuseBounds};
use anyhow::{Context, Result, bail};
use rnaa_analysis::design::CorrelationModelLimits;
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_stages::{
    analysis_request::{
        AnalysisRequest, CorrOptions, CorrelationRequestInputs, FrozenCorrelationRequest,
        ModelPreparation,
    },
    corr::{CorrelationInput, CorrelationModelPreparationPlan},
};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, RunRecord,
    config::CorrModuleConfig,
    generations::{GenerationMetadataPlan, OutputGroup},
    jobs::lifecycle::OwnedStage,
    resources::{ExecutionResources, ResourceRequest, ResourceReservation},
};
use std::path::Path;

pub(super) struct Inputs<'a> {
    pub owned: &'a OwnedStage<'a>,
    pub currency: &'a AnalysisCurrency,
    pub runs: &'a [RunRecord],
    pub matrix: &'a ManifestArtifact,
    pub sheet: &'a Path,
    pub source: &'a ManifestArtifact,
    pub config_size: CorrelationConfigSize,
    pub modules: Option<&'a CorrModuleConfig>,
}
impl Inputs<'_> {
    fn capture(&self) -> Result<CorrelationRequestInputs> {
        CorrelationRequestInputs::capture_checked(
            CorrelationInput::Verified(self.matrix),
            self.sheet,
            self.currency.reference.gene_annotation_path.as_deref(),
            &self.currency.config,
            self.modules,
            self.owned.fence,
        )
    }
    fn inspect(&self, resources: &ExecutionResources, phase: &str) -> Result<ResourceReservation> {
        let matrix = MatrixReadAdmission::capture(Path::new(&self.matrix.path))?;
        if self.matrix.bytes != matrix.bytes() {
            bail!("correlation matrix size changed before admission");
        }
        let request = self
            .config_size
            .inspection_request(matrix.request().memory_bytes, admission_process_overhead())?;
        resources.reserve(phase, request, self.owned.fence)
    }
    pub fn try_reuse(&self, resources: Option<&ExecutionResources>) -> Result<bool> {
        let OwnedStage { db, paths, .. } = *self.owned;
        let (limits, bounds, validation) = if let Some(resources) = resources {
            let inspection = self.inspect(resources, "cache-inspect")?;
            let metadata = db
                .analysis_publication_metadata_plan(self.currency.eligibility.cohort())?
                .with_config_file(&paths.config_path)?;
            let bounds = self.bounds(metadata.limits.max_json_bytes)?;
            // Matrix inspection already carries the fixed process allowance.
            let memory = metadata
                .memory_bytes
                .checked_sub(GenerationMetadataPlan::PROCESS_MEMORY_BYTES)
                .and_then(|bytes| bytes.checked_add(inspection.snapshot().requested.memory_bytes))
                .context("cache validation estimate overflow")?;
            drop(inspection);
            let claim = resources.reserve(
                "cache-validate",
                ResourceRequest::on_disk(
                    1,
                    memory,
                    paths.root.clone(),
                    bounds
                        .observation_bytes
                        .checked_add(16 * 1024 * 1024)
                        .context("cache observation disk estimate overflow")?,
                ),
                self.owned.fence,
            )?;
            (metadata.limits, bounds, Some(claim))
        } else {
            // The small path verifies an existing result without a native fit.
            if admission_process_overhead() > 0 {
                bail!("correlation cache proof needs an admitted process allowance");
            }
            let sheet_bytes = std::fs::metadata(self.sheet)?.len();
            let config_file_bytes = std::fs::metadata(&paths.config_path)?.len();
            if self.matrix.bytes > SMALL_MATRIX_BYTES
                || self.config_size.encoded > 64 * 1024
                || config_file_bytes > 64 * 1024
                || self
                    .source
                    .bytes
                    .checked_add(sheet_bytes)
                    .is_none_or(|n| n > SMALL_JSON)
            {
                bail!("correlation cache metadata exceeds the small validation baseline");
            }
            let bounds = ReuseBounds {
                json_bytes: SMALL_JSON,
                observation_bytes: SMALL_JSON,
            };
            (small_limits(Some(config_file_bytes)), bounds, None)
        };
        let bounded = db.with_inspection_limits(limits)?;
        let inputs = self.capture()?;
        if let Some(claim) = &validation {
            bounded.append_event(
                "corr",
                None,
                "model cache resources admitted",
                serde_json::json!({
                    "model":"correlation-cache-v1","attempt_id":self.owned.attempt,
                    "memory_bytes":claim.snapshot().requested.memory_bytes,
                    "observation_bytes":bounds.observation_bytes,"max_json_bytes":bounds.json_bytes,
                }),
            )?;
        }
        self.reuse_captured(&bounded, &inputs, bounds)
    }

    fn reuse_captured(
        &self,
        bounded: &Database,
        inputs: &CorrelationRequestInputs,
        bounds: ReuseBounds,
    ) -> Result<bool> {
        let subject = bounded.project_id();
        if inputs.model_inputs().is_none() {
            let mut request = inputs.prepare_checked(
                &self.currency.config,
                self.modules,
                ModelPreparation::Configured,
                self.owned.fence,
            )?;
            self.currency.bind(&mut request, self.source)?;
            return self.reconcile(bounded, &request, bounds, None);
        }
        let selected = bounded.generation_head(OutputGroup::Corr, subject)?;
        let try_head = |head: &rnaa_storage::generations::GenerationHead| -> Result<bool> {
            let descriptor = head
                .paths(self.owned.paths)?
                .corr_project_dir(subject)
                .join(super::corr_contract::DESCRIPTOR);
            let Some(verified) = bounded.prepare_generation_reuse(head, self.owned.fence)? else {
                return Ok(false);
            };
            let Some(witness) = verified.file_witness(&descriptor) else {
                return Ok(false);
            };
            if witness.bytes > bounds.json_bytes {
                bail!("cached correlation descriptor needs a larger admitted validation envelope");
            }
            let Some((mut request, decoded)) = inputs.cached_request_checked(
                witness,
                bounds.json_bytes,
                &self.currency.config,
                self.modules,
                self.owned.fence,
            )?
            else {
                return Ok(false);
            };
            self.currency.bind(&mut request, self.source)?;
            self.reconcile(bounded, &request, bounds, Some((verified, decoded)))
        };
        if let Some(head) = &selected
            && try_head(head)?
        {
            return Ok(true);
        }
        for head in bounded.committed_generation_history(OutputGroup::Corr, subject)? {
            if selected
                .as_ref()
                .is_some_and(|selected| selected.generation_id == head.generation_id)
            {
                continue;
            }
            if try_head(&head)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn reconcile(
        &self,
        bounded: &Database,
        request: &AnalysisRequest<CorrOptions>,
        bounds: ReuseBounds,
        prepared: Option<PreparedCandidate>,
    ) -> Result<bool> {
        let contract = super::corr_contract::Contract::new(
            &self.currency.config,
            request
                .inputs
                .iter()
                .any(|source| source.kind == "ANNOTATION"),
        );
        let reuse = super::reuse::AnalysisReuse {
            paths: self.owned.paths,
            db: bounded,
            currency: self.currency,
            runs: self.runs,
            group: OutputGroup::Corr,
            contrasts: None,
            fence: self.owned.fence,
        };
        let subject = bounded.project_id();
        Ok(reuse
            .reconcile(
                request,
                |paths| {
                    contract.output_contract(
                        &paths.corr_dir,
                        subject,
                        paths.manifest_path("corr", subject),
                    )
                },
                Some(bounds),
                prepared,
            )?
            .is_some())
    }

    /// Reuse bounds: the catalog's JSON limit and the observed input bytes.
    fn bounds(&self, json_bytes: u64) -> Result<ReuseBounds> {
        Ok(ReuseBounds {
            json_bytes,
            observation_bytes: self
                .source
                .bytes
                .checked_add(std::fs::metadata(self.sheet)?.len())
                .context("preparation observation size overflow")?,
        })
    }

    pub fn prepare(&self, resources: &ExecutionResources) -> Result<Prepared> {
        let OwnedStage {
            db, paths, fence, ..
        } = *self.owned;
        let config = &self.currency.config;
        let inspection = self.inspect(resources, "compute")?;
        let inspection_memory = inspection.snapshot().requested.memory_bytes;
        let inputs = self.capture()?;
        let input_bytes = inputs
            .model_inputs()
            .map_or(0, |inputs| inputs.input_memory_bytes());
        let catalog = db
            .analysis_publication_metadata_plan(self.currency.eligibility.cohort())?
            .with_config_file(&paths.config_path)?;
        drop(inspection);
        let preparation = inputs
            .model_inputs()
            .map(|model| {
                let memory = inspection_memory
                    .checked_add(input_bytes)
                    .context("correlation model planning estimate overflow")?;
                let _planning =
                    resources.reserve("model-plan", ResourceRequest::compute(1, memory), fence)?;
                CorrelationModelPreparationPlan::capture_checked(
                    model,
                    &config.corr.model,
                    &config.metadata,
                    CorrelationModelLimits::from_mebibytes(config.corr.max_memory_mb)?,
                    fence,
                )
            })
            .transpose()?;
        let expansion = preparation
            .as_ref()
            .map_or(0, |p| p.expansion().memory_bytes);
        let calculate = || -> Option<(u64, u64, u64)> {
            // Inspection already accounts for fixed process memory.
            let catalog_work = catalog
                .memory_bytes
                .checked_sub(GenerationMetadataPlan::PROCESS_MEMORY_BYTES)?;
            let memory = inspection_memory
                .checked_add(input_bytes)?
                .checked_add(expansion.checked_mul(4)?)?
                .checked_add(catalog_work)?;
            let metadata = inputs.inputs().iter().find(|s| s.kind == "METADATA")?.bytes;
            let snapshot = (64 * 1024_u64)
                .checked_add(self.config_size.encoded.checked_mul(16)?)?
                .checked_add(input_bytes.checked_mul(4)?)?
                .checked_add(expansion.checked_mul(4)?)?;
            let output = (16 * 1024 * 1024_u64)
                .checked_add(snapshot)?
                .checked_add(self.source.bytes.checked_add(metadata)?.checked_mul(2)?)?;
            Some((memory, output, snapshot))
        };
        let (memory, output, snapshot) =
            calculate().context("correlation request preparation estimate overflow")?;
        db.append_event(
            "corr",
            None,
            "model preparation resources planned",
            serde_json::json!({
                "model":"correlation-preparation-v1","memory_bytes":memory,"output_bytes":output,
                "input_bytes":input_bytes,"expansion_bytes":expansion,
                "attempt_id":self.owned.attempt,
            }),
        )?;
        let reservation = resources.reserve(
            "model-prepare",
            ResourceRequest::on_disk(1, memory, paths.root.clone(), output),
            fence,
        )?;
        let bounded = db.with_inspection_limits(catalog.limits)?;
        let preparation = preparation
            .as_ref()
            .map_or(ModelPreparation::Configured, ModelPreparation::Planned);
        let mut request = inputs.prepare_checked(config, self.modules, preparation, fence)?;
        bounded.append_event(
            "corr",
            None,
            "model preparation resources admitted",
            serde_json::json!({
                "model":"correlation-preparation-v1","memory_bytes":memory,"output_bytes":output,
                "attempt_id":self.owned.attempt,
            }),
        )?;
        self.currency.bind(&mut request, self.source)?;
        Ok(Prepared {
            request,
            db: bounded,
            verification_memory_bytes: self
                .config_size
                .memory
                .checked_add(catalog.memory_bytes)
                .context("correlation execution verification memory overflow")?,
            bounds: self.bounds(catalog.limits.max_json_bytes)?,
            max_snapshot_bytes: snapshot,
            reservation,
        })
    }
}
pub(super) struct Prepared {
    // Decoded request drops before its reservation, including all failure paths.
    pub request: AnalysisRequest<CorrOptions>,
    pub db: Database,
    pub verification_memory_bytes: u64,
    pub bounds: ReuseBounds,
    max_snapshot_bytes: u64,
    reservation: ResourceReservation,
}
impl Prepared {
    pub fn freeze(self, path: &Path, fence: &Fence<'_>) -> Result<FrozenCorrelationRequest> {
        let frozen = self
            .request
            .freeze_checked(path, self.max_snapshot_bytes, fence)?;
        drop(self.reservation);
        Ok(frozen)
    }
}
