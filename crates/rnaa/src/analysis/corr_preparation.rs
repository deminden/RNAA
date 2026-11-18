//! Admit input planning/native fitting, then evict models before later waits.
use super::reuse::ReuseBounds;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    generations::{GenerationInspectionLimits, OutputGroup},
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_stages::{
    analysis_request::{
        AnalysisRequest, CorrOptions, CorrelationRequestInputs, FrozenCorrelationRequest,
    },
    corr::{CorrelationModelPreparationPlan, ModuleGseaParams},
    design::CorrelationModelLimits,
};
use std::path::Path;
mod converted;

const CACHE_JSON: u64 = 128 * 1024;
pub(super) struct Inputs<'a> {
    pub attempt: &'a str,
    pub matrix: &'a Path,
    pub sheet: &'a Path,
    pub annotation: Option<&'a Path>,
    pub config: &'a ProjectConfig,
    pub modules: Option<&'a ModuleGseaParams>,
    pub matrix_bytes: Option<u64>,
    pub source_bytes: u64,
}
impl Inputs<'_> {
    fn capture(&self, db: &Database, matrix_bytes: u64) -> Result<CorrelationRequestInputs> {
        CorrelationRequestInputs::capture_checked(
            self.matrix,
            self.sheet,
            self.annotation,
            self.config,
            self.modules,
            Some(matrix_bytes),
            &|| db.check_job(),
        )
    }
    fn matrix_admission(&self) -> Result<MatrixReadAdmission> {
        let admission = MatrixReadAdmission::capture(self.matrix)?;
        if self
            .matrix_bytes
            .is_some_and(|bytes| bytes != admission.bytes())
        {
            bail!("correlation matrix size changed before admission");
        }
        Ok(admission)
    }
    /// Deliberately small validation baseline: no table decode or native fit.
    /// Larger cache metadata goes through the admitted preparation/reuse path.
    pub fn try_reuse(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        bind: &impl Fn(&mut AnalysisRequest<CorrOptions>) -> Result<()>,
        reconcile: &impl Fn(&Database, &AnalysisRequest<CorrOptions>, ReuseBounds) -> Result<bool>,
    ) -> Result<bool> {
        let check = || db.check_job();
        let config_bytes = rnaa_core::util::json_size_checked(self.config, &check)?;
        let sheet_bytes = std::fs::metadata(self.sheet)?.len();
        let config_file_bytes = std::fs::metadata(&paths.config_path)?.len();
        let matrix_bytes = self
            .matrix_bytes
            .unwrap_or(std::fs::metadata(self.matrix)?.len());
        if matrix_bytes > super::corr_metadata::SMALL_MATRIX_BYTES
            || config_bytes > 64 * 1024
            || config_file_bytes > 64 * 1024
            || self
                .source_bytes
                .checked_add(sheet_bytes)
                .is_none_or(|n| n > CACHE_JSON)
        {
            bail!("correlation cache metadata exceeds the small validation baseline");
        }
        let bounded = db.with_inspection_limits(GenerationInspectionLimits {
            max_json_bytes: CACHE_JSON,
            max_tree_entries: 4096,
            max_catalog_rows: 1024,
            config_file_bytes: Some(config_file_bytes),
            max_tree_depth: 64,
        })?;
        let inputs = self.capture(&bounded, matrix_bytes)?;
        self.reuse_captured(
            &bounded,
            paths,
            &inputs,
            ReuseBounds {
                json_bytes: CACHE_JSON,
                observation_bytes: CACHE_JSON,
            },
            bind,
            reconcile,
        )
    }

    fn reuse_captured(
        &self,
        bounded: &Database,
        paths: &ProjectPaths,
        inputs: &CorrelationRequestInputs,
        bounds: ReuseBounds,
        bind: &impl Fn(&mut AnalysisRequest<CorrOptions>) -> Result<()>,
        reconcile: &impl Fn(&Database, &AnalysisRequest<CorrOptions>, ReuseBounds) -> Result<bool>,
    ) -> Result<bool> {
        let db = bounded;
        let check = || db.check_job();
        if inputs.model_inputs().is_none() {
            let mut request = inputs.prepare_checked(self.config, self.modules, None, &check)?;
            bind(&mut request)?;
            return reconcile(bounded, &request, bounds);
        }
        let selected = bounded.generation_head(OutputGroup::Corr, db.project_id())?;
        let try_head = |head: &rnaa_core::generations::GenerationHead| -> Result<bool> {
            let descriptor = head
                .paths(paths)?
                .corr_project_dir(db.project_id())
                .join("rnaa_corr_request.json");
            let Some(verified) = bounded.prepare_generation_reuse(head)? else {
                return Ok(false);
            };
            let Some(witness) = verified.file_witness(&descriptor) else {
                return Ok(false);
            };
            if witness.bytes > bounds.json_bytes {
                bail!("cached correlation descriptor needs a larger admitted validation envelope");
            }
            let Some(mut request) = inputs.cached_request_checked(
                witness,
                bounds.json_bytes,
                self.config,
                self.modules,
                &check,
            )?
            else {
                return Ok(false);
            };
            bind(&mut request)?;
            reconcile(bounded, &request, bounds)
        };
        if let Some(head) = &selected
            && try_head(head)?
        {
            return Ok(true);
        }
        for head in bounded.committed_generation_history(OutputGroup::Corr, db.project_id())? {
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

    pub fn try_reuse_admitted(
        &self,
        resources: &ExecutionResources,
        db: &Database,
        paths: &ProjectPaths,
        bind: &impl Fn(&mut AnalysisRequest<CorrOptions>) -> Result<()>,
        reconcile: &impl Fn(&Database, &AnalysisRequest<CorrOptions>, ReuseBounds) -> Result<bool>,
    ) -> Result<bool> {
        let check = || db.check_job();
        let matrix_admission = self.matrix_admission()?;
        let matrix_read = matrix_admission.request()?;
        let config = rnaa_core::util::json_size_checked(self.config, &check)?
            .checked_mul(128)
            .context("cache configuration estimate overflow")?;
        let inspection = resources.reserve(
            "cache-inspect",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: matrix_read
                    .memory_bytes
                    .checked_add(config)
                    .context("cache inspection estimate overflow")?,
                disks: matrix_read.disks.clone(),
            },
            &check,
        )?;
        let metadata = db
            .publication_metadata_plan()?
            .with_config_file(&paths.config_path)?;
        let observations = self
            .source_bytes
            .checked_add(std::fs::metadata(self.sheet)?.len())
            .context("cache observation size overflow")?;
        drop(inspection);
        let memory = metadata
            .memory_bytes
            .checked_add(config)
            .and_then(|n| n.checked_add(matrix_read.memory_bytes))
            .context("cache validation estimate overflow")?;
        let _validation = resources.reserve(
            "cache-validate",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: memory,
                disks: {
                    let mut disks = matrix_read.disks.clone();
                    disks.push(DiskRequest {
                        path: paths.root.clone(),
                        bytes: observations
                            .checked_add(16 * 1024 * 1024)
                            .context("cache observation disk estimate overflow")?,
                    });
                    disks
                },
            },
            &check,
        )?;
        let bounded = db.with_inspection_limits(metadata.limits)?;
        let inputs = self.capture(&bounded, matrix_admission.bytes())?;
        bounded.append_event(
            "corr",
            None,
            "model cache resources admitted",
            serde_json::json!({
                "model":"correlation-cache-v1","attempt_id":self.attempt,"memory_bytes":memory,
                "observation_bytes":observations,"max_json_bytes":metadata.limits.max_json_bytes,
            }),
        )?;
        self.reuse_captured(
            &bounded,
            paths,
            &inputs,
            ReuseBounds {
                json_bytes: metadata.limits.max_json_bytes,
                observation_bytes: observations,
            },
            bind,
            reconcile,
        )
    }

    /// Reuse bounds: the catalog's JSON limit and the observed input bytes.
    fn bounds(&self, json_bytes: u64) -> Result<ReuseBounds> {
        Ok(ReuseBounds {
            json_bytes,
            observation_bytes: self
                .source_bytes
                .checked_add(std::fs::metadata(self.sheet)?.len())
                .context("preparation observation size overflow")?,
        })
    }

    /// Plan the adjustment model's expansion under a short claim.
    fn plan_model(
        &self,
        resources: &ExecutionResources,
        model: &rnaa_stages::corr::CorrelationModelInputPlan,
        memory_bytes: u64,
        disks: Vec<DiskRequest>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<CorrelationModelPreparationPlan> {
        let _planning = resources.reserve(
            "model-plan",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes,
                disks,
            },
            check,
        )?;
        CorrelationModelPreparationPlan::capture_checked(
            model,
            &self.config.corr.model,
            &self.config.metadata,
            CorrelationModelLimits::from_config(&self.config.corr)?,
            check,
        )
    }

    pub fn prepare(
        &self,
        resources: &ExecutionResources,
        db: &Database,
        paths: &ProjectPaths,
    ) -> Result<Prepared> {
        if let Some(prepared) = converted::try_prepare(self, resources, db, paths)? {
            return Ok(prepared);
        }
        let check = || db.check_job();
        let matrix_admission = self.matrix_admission()?;
        let matrix_read = matrix_admission.request()?;
        let config_bytes = rnaa_core::util::json_size_checked(self.config, &check)?;
        let configuration = config_bytes
            .checked_mul(128)
            .context("correlation configuration estimate overflow")?;
        let inspection = resources.reserve(
            "compute",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: matrix_read
                    .memory_bytes
                    .checked_add(configuration)
                    .context("correlation inspection estimate overflow")?,
                disks: matrix_read.disks.clone(),
            },
            &check,
        )?;
        let inputs = self.capture(db, matrix_admission.bytes())?;
        let input_bytes = inputs
            .model_inputs()
            .map_or(0, |inputs| inputs.input_memory_bytes());
        let catalog = db
            .publication_metadata_plan()?
            .with_config_file(&paths.config_path)?;
        drop(inspection);
        let preparation = inputs
            .model_inputs()
            .map(|model| {
                let memory = matrix_read
                    .memory_bytes
                    .checked_add(configuration)
                    .and_then(|n| n.checked_add(input_bytes))
                    .context("correlation model planning estimate overflow")?;
                self.plan_model(resources, model, memory, matrix_read.disks.clone(), &check)
            })
            .transpose()?;
        let expansion = preparation
            .as_ref()
            .map_or(0, |p| p.expansion().memory_bytes);
        let calculate = || -> Option<(u64, u64, u64)> {
            let memory = matrix_read
                .memory_bytes
                .checked_add(configuration)?
                .checked_add(input_bytes.checked_mul(2)?)?
                .checked_add(expansion.checked_mul(4)?)?
                .checked_add(catalog.memory_bytes)?;
            let metadata = inputs.inputs().iter().find(|s| s.kind == "METADATA")?.bytes;
            let snapshot = (64 * 1024_u64)
                .checked_add(config_bytes.checked_mul(16)?)?
                .checked_add(input_bytes.checked_mul(4)?)?
                .checked_add(expansion.checked_mul(4)?)?;
            let output = (16 * 1024 * 1024_u64)
                .checked_add(snapshot)?
                .checked_add(self.source_bytes.checked_add(metadata)?.checked_mul(2)?)?;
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
                "attempt_id":self.attempt,
            }),
        )?;
        let reservation = resources.reserve(
            "model-prepare",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: memory,
                disks: {
                    let mut disks = matrix_read.disks;
                    disks.push(DiskRequest {
                        path: paths.root.clone(),
                        bytes: output,
                    });
                    disks
                },
            },
            &check,
        )?;
        let bounded = db.with_inspection_limits(catalog.limits)?;
        let request =
            inputs.prepare_checked(self.config, self.modules, preparation.as_ref(), &check)?;
        bounded.append_event(
            "corr",
            None,
            "model preparation resources admitted",
            serde_json::json!({
                "model":"correlation-preparation-v1","memory_bytes":memory,"output_bytes":output,
                "attempt_id":self.attempt,
            }),
        )?;
        Ok(Prepared {
            request,
            db: bounded,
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
    pub bounds: ReuseBounds,
    max_snapshot_bytes: u64,
    reservation: ResourceReservation,
}
impl Prepared {
    pub fn freeze(self, path: &Path) -> Result<FrozenCorrelationRequest> {
        let frozen = self
            .request
            .freeze_checked(path, self.max_snapshot_bytes, &|| self.db.check_job())?;
        drop(self.reservation);
        Ok(frozen)
    }
}
