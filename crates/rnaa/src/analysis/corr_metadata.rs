//! Bound producer/custom metadata preparation before allocating tables or models.
use super::{
    currency::AnalysisCurrency,
    custom_matrix,
    inputs::{CorrelationConfigSize, admission_process_overhead},
    producer,
};
use anyhow::{Context, Result, anyhow, bail};
use rnaa_stages::{
    corr::{CorrelationHeaderPlan, CorrelationInput, MetadataInputPlan},
    matrix_io::MatrixReadAdmission,
};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectPaths, RunRecord,
    error::{Condition, condition, tag},
    generations::{GenerationInspectionLimits, GenerationMetadataPlan},
    resources::{ExecutionResources, ResourceRequest},
};
use std::path::{Path, PathBuf};
pub(super) const SMALL_JSON: u64 = 128 * 1024;
pub(super) const SMALL_MATRIX_BYTES: u64 = 16 * 1024 * 1024;

pub(super) fn small_limits(config_file_bytes: Option<u64>) -> GenerationInspectionLimits {
    GenerationInspectionLimits {
        max_json_bytes: SMALL_JSON,
        max_catalog_rows: 1024,
        max_tree_entries: 4096,
        max_tree_depth: 64,
        config_file_bytes,
    }
}

pub(super) struct Inputs<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub currency: &'a AnalysisCurrency,
    pub runs: &'a [RunRecord],
    pub matrix: &'a Path,
    pub producer: bool,
    pub staging: &'a Path,
    pub attempt: &'a str,
    pub fence: &'a Fence<'a>,
}
pub(super) struct Prepared {
    pub sheet: PathBuf,
    pub source: ManifestArtifact,
    pub matrix: ManifestArtifact,
    pub runs: Option<Vec<RunRecord>>,
}
struct Plan {
    table: MetadataInputPlan,
    header: Option<CorrelationHeaderPlan>,
    catalog: GenerationMetadataPlan,
}
impl Inputs<'_> {
    fn catalog_plan(&self) -> Result<GenerationMetadataPlan> {
        let plan = if self.producer {
            self.db
                .analysis_publication_metadata_plan(self.currency.eligibility.cohort())?
        } else {
            self.db
                .custom_matrix_metadata_plan(self.currency.eligibility.cohort())?
        };
        plan.with_config_file(&self.paths.config_path)
    }

    fn capture(&self, small: bool, admitted_matrix_bytes: Option<u64>) -> Result<Plan> {
        let table = MetadataInputPlan::capture_checked(
            &self.paths.samplesheet_path(),
            small.then_some(SMALL_JSON),
            self.fence,
        )?;
        let header = if self.producer {
            None
        } else {
            let bytes = std::fs::metadata(self.matrix)?.len();
            if small && bytes > SMALL_MATRIX_BYTES {
                return Err(tag(
                    anyhow!("matrix input exceeds its bounded startup byte limit"),
                    Condition::ResourceRefused,
                ));
            }
            Some(CorrelationHeaderPlan::capture_checked(
                CorrelationInput::Path {
                    path: self.matrix,
                    admitted_bytes: admitted_matrix_bytes.or(small.then_some(bytes)),
                },
                self.fence,
            )?)
        };
        if let Some(header) = &header
            && header.memory_bytes()
                > rnaa_analysis::design::CorrelationModelLimits::from_mebibytes(
                    self.currency.config.corr.max_memory_mb,
                )?
                .max_expansion_bytes
        {
            bail!("correlation matrix header exceeds its declared decoded-memory allowance");
        }
        let catalog = self.catalog_plan()?;
        Ok(Plan {
            table,
            header,
            catalog,
        })
    }
    pub fn prepare(
        &self,
        config_size: CorrelationConfigSize,
    ) -> Result<(Prepared, Option<ExecutionResources>)> {
        let resident_bytes = admission_process_overhead();
        if resident_bytes == 0
            && let Some(prepared) = self.try_small(config_size.encoded)?
        {
            return Ok((prepared, None));
        }
        self.fence.poll()?;
        let resources = crate::context::ProjectCtx::new(self.paths, self.db, &self.currency.config)
            .open_resources("corr", self.attempt, None)?;
        let matrix_admission = MatrixReadAdmission::capture(self.matrix)?;
        let matrix_read = matrix_admission.request();
        let inspection = resources.reserve(
            "metadata-inspect",
            config_size.inspection_request(matrix_read.memory_bytes, resident_bytes)?,
            self.fence,
        )?;
        let plan = self.capture(false, Some(matrix_admission.bytes()))?;
        let (table_memory, memory, output) =
            self.estimates(&plan, config_size.memory, matrix_read.memory_bytes)?;
        let memory = memory
            .checked_add(admission_process_overhead())
            .context("metadata preparation estimate overflow")?;
        drop(inspection);
        let details = serde_json::json!({
            "model": "correlation-metadata-v1", "attempt_id": self.attempt,
            "memory_bytes": memory, "output_bytes": output,
        });
        self.db
            .append_event("corr", None, "metadata resources planned", details.clone())?;
        let _preparation = resources.reserve(
            "metadata-prepare",
            ResourceRequest::on_disk(1, memory, self.paths.support_dir.clone(), output),
            self.fence,
        )?;
        if self.catalog_plan()? != plan.catalog {
            return Err(tag(
                anyhow!(
                    "correlation metadata catalog/configuration plan changed during admission; retry"
                ),
                Condition::InputChanged,
            ));
        }
        let bounded = self.db.with_inspection_limits(plan.catalog.limits)?;
        bounded.append_event("corr", None, "metadata resources admitted", details)?;
        let prepared = self.execute(
            &plan,
            &bounded,
            &producer::Budget {
                json_bytes: plan.catalog.limits.max_json_bytes,
                table_memory_bytes: table_memory,
                output_bytes: output,
            },
        )?;
        Ok((prepared, Some(resources)))
    }
    /// Prepare within a small fixed envelope without opening the compute pool,
    /// when inputs are small enough; `None` when they are not.
    fn try_small(&self, config_bytes: u64) -> Result<Option<Prepared>> {
        // A fixed startup envelope permits verified small reuse with an
        // unavailable compute pool. It never invokes native model construction.
        const SMALL_CONFIG: u64 = 16 * 1024;
        if config_bytes > SMALL_CONFIG
            || std::fs::metadata(&self.paths.config_path)?.len() > SMALL_CONFIG
            || std::fs::metadata(self.paths.samplesheet_path())?.len() > SMALL_JSON
            || std::fs::metadata(self.matrix)?.len() > SMALL_MATRIX_BYTES
        {
            return Ok(None);
        }
        let plan = match self.capture(true, None) {
            Ok(plan) => plan,
            Err(error) if condition(&error) == Some(Condition::ResourceRefused) => return Ok(None),
            Err(error) => return Err(error),
        };
        let header_memory = plan
            .header
            .as_ref()
            .map_or(0, |header| header.memory_bytes());
        let inputs_memory = plan
            .table
            .memory_bytes()
            .checked_add(header_memory)
            .context("metadata input estimate overflow")?;
        let limits = plan.catalog.limits;
        if limits
            .config_file_bytes
            .is_none_or(|bytes| bytes > SMALL_CONFIG)
            || limits.max_json_bytes > 768 * 1024
            || inputs_memory > 2 * 1024 * 1024
            || plan.table.source().bytes > SMALL_JSON
        {
            return Ok(None);
        }
        let bounded = self
            .db
            .with_inspection_limits(small_limits(limits.config_file_bytes))?;
        match self.execute(
            &plan,
            &bounded,
            &producer::Budget {
                json_bytes: SMALL_JSON,
                table_memory_bytes: 12 * 1024 * 1024,
                output_bytes: 4 * 1024 * 1024,
            },
        ) {
            Ok(prepared) => Ok(Some(prepared)),
            Err(error) if condition(&error) == Some(Condition::ResourceRefused) => {
                self.fence.poll()?;
                tracing::debug!(error=%error, "correlation metadata requires an admitted envelope");
                Ok(None)
            }
            Err(error) => Err(error),
        }
    }
    fn execute(&self, plan: &Plan, db: &Database, budget: &producer::Budget) -> Result<Prepared> {
        self.fence.poll()?;
        let prepared = if self.producer {
            producer::prepare(self, db, &plan.table, budget)?
        } else {
            let header = plan
                .header
                .as_ref()
                .context("custom matrix header plan missing")?;
            let columns = header.samples(header.memory_bytes(), self.fence)?;
            let custom = custom_matrix::prepare_checked(
                crate::context::ProjectCtx::new(self.paths, db, &self.currency.config),
                self.runs,
                &columns,
                self.staging,
                &plan.table,
                custom_matrix::Limits {
                    output_bytes: budget.output_bytes,
                    memory_bytes: budget.table_memory_bytes,
                },
                self.fence,
            )?;
            Prepared {
                sheet: custom.sheet,
                source: custom.source,
                matrix: header.source().clone(),
                runs: Some(custom.runs),
            }
        };
        for source in [&prepared.source, &prepared.matrix] {
            source.require_current(
                self.fence,
                "correlation source changed during metadata preparation",
            )?;
        }
        Ok(prepared)
    }
    /// Table memory, total memory and output bytes for admitted preparation.
    fn estimates(
        &self,
        plan: &Plan,
        config_memory: u64,
        matrix_memory: u64,
    ) -> Result<(u64, u64, u64)> {
        // Matrix inspection includes the fixed process cost. Custom matrices
        // also collect and filter catalog identities before preparing the table.
        let catalog_memory =
            plan.catalog.memory_bytes - GenerationMetadataPlan::PROCESS_MEMORY_BYTES;
        let table_memory = if self.producer {
            plan.table.selected_memory_bytes(self.runs, self.fence)?
        } else {
            plan.table
                .memory_bytes()
                .checked_add(catalog_memory)
                .context("metadata table estimate overflow")?
        };
        let memory = table_memory
            .checked_add(catalog_memory)
            .and_then(|n| n.checked_add(config_memory))
            .and_then(|n| {
                n.checked_add(
                    plan.header
                        .as_ref()
                        .map_or(0, |h| h.memory_bytes())
                        .checked_mul(2)?,
                )
            })
            .and_then(|n| n.checked_add(matrix_memory))
            .context("metadata preparation estimate overflow")?;
        let output = plan
            .table
            .output_bytes()
            .checked_add(
                plan.catalog
                    .limits
                    .max_json_bytes
                    .checked_mul(2)
                    .context("metadata output estimate overflow")?,
            )
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .context("metadata output estimate overflow")?;
        Ok((table_memory, memory, output))
    }
}
