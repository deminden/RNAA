//! Bound producer/custom metadata preparation before allocating tables or models.
use super::{custom_matrix, producer};
use crate::quality;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths, ReferenceBundle, RunRecord,
    generations::{GenerationInspectionLimits, GenerationMetadataPlan},
    references::ReferenceSelection,
    resources::{DiskRequest, ExecutionResources, ReservationOwner, ResourceRequest},
};
use rnaa_stages::{
    corr::{CorrelationHeaderPlan, MetadataInputPlan},
    matrix_io::MatrixReadAdmission,
};
use std::path::{Path, PathBuf};
mod converted;
const SMALL_JSON: u64 = 128 * 1024;
pub(super) const SMALL_MATRIX_BYTES: u64 = rnaa_stages::matrix_io::MEMORY_COPY_BYTES;

pub(super) struct Inputs<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub config: &'a ProjectConfig,
    pub runs: &'a [RunRecord],
    pub eligibility: &'a quality::Snapshot,
    pub reference: &'a ReferenceBundle,
    pub reference_guard: &'a ReferenceSelection,
    pub matrix: &'a Path,
    pub producer: bool,
    pub staging: &'a Path,
    pub attempt: &'a str,
}
pub(super) struct Prepared {
    pub sheet: PathBuf,
    pub source: ManifestArtifact,
    pub matrix: ManifestArtifact,
    pub runs: Option<Vec<RunRecord>>,
}
/// Cohort data drops before the allowance that owns it, including error paths.
pub(super) struct RetainedRuns {
    pub rows: Vec<RunRecord>,
    pub _capacity: Option<rnaa_core::resources::ResourceReservation>,
}
impl std::ops::Deref for RetainedRuns {
    type Target = [RunRecord];
    fn deref(&self) -> &Self::Target {
        &self.rows
    }
}
struct Plan {
    table: MetadataInputPlan,
    header: Option<CorrelationHeaderPlan>,
    catalog: GenerationMetadataPlan,
    config_bytes: u64,
}
impl Inputs<'_> {
    pub fn prepare_converted(
        &self,
        resources: &ExecutionResources,
    ) -> Result<Option<super::converted_matrix::Retained<Prepared>>> {
        converted::prepare(self, resources)
    }
    fn capture(&self, small: bool, admitted_matrix_bytes: Option<u64>) -> Result<Plan> {
        let check = || self.db.check_job();
        let table = MetadataInputPlan::capture_checked(
            &self.paths.samplesheet_path(),
            small.then_some(SMALL_JSON),
            &check,
        )?;
        let header = if self.producer {
            None
        } else {
            let bytes = std::fs::metadata(self.matrix)?.len();
            if small && bytes > SMALL_MATRIX_BYTES {
                bail!("matrix input exceeds its bounded startup byte limit");
            }
            Some(CorrelationHeaderPlan::capture_checked(
                self.matrix,
                admitted_matrix_bytes.or(small.then_some(bytes)),
                &check,
            )?)
        };
        if let Some(header) = &header
            && header.memory_bytes()
                > rnaa_stages::design::CorrelationModelLimits::from_config(&self.config.corr)?
                    .max_expansion_bytes
        {
            bail!("correlation matrix header exceeds its declared decoded-memory allowance");
        }
        let catalog = self
            .db
            .publication_metadata_plan()?
            .with_config_file(&self.paths.config_path)?;
        let config_bytes = rnaa_core::util::json_size_checked(self.config, &check)?;
        Ok(Plan {
            table,
            header,
            catalog,
            config_bytes,
        })
    }
    pub fn prepare(&self, resources: &mut Option<ExecutionResources>) -> Result<Prepared> {
        if let Some(prepared) = self.try_small()? {
            return Ok(prepared);
        }
        self.db.check_job()?;
        let resources = if let Some(resources) = resources.as_ref() {
            resources
        } else {
            *resources = Some(ExecutionResources::open(
                &self.config.resources,
                ReservationOwner {
                    project_root: self.paths.root.canonicalize()?,
                    attempt_id: self.attempt.into(),
                    stage: "corr".into(),
                    run_accession: None,
                },
            )?);
            resources.as_ref().expect("opened resources")
        };
        let check = || self.db.check_job();
        let config_bytes = rnaa_core::util::json_size_checked(self.config, &check)?;
        let matrix_admission = MatrixReadAdmission::capture(self.matrix)?;
        let matrix_read = matrix_admission.request()?;
        let inspection = resources.reserve(
            "metadata-inspect",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: config_bytes
                    .checked_mul(128)
                    .and_then(|n| n.checked_add(matrix_read.memory_bytes))
                    .context("metadata inspection estimate overflow")?,
                disks: matrix_read.disks.clone(),
            },
            &check,
        )?;
        let plan = self.capture(false, Some(matrix_admission.bytes()))?;
        let (table_memory, memory, output) = estimates(&plan, matrix_read.memory_bytes)?;
        drop(inspection);
        self.db.append_event("corr", None, "metadata resources planned", serde_json::json!({
            "model":"correlation-metadata-v1","attempt_id":self.attempt,"memory_bytes":memory,"output_bytes":output,
        }))?;
        let _preparation = resources.reserve(
            "metadata-prepare",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: memory,
                disks: {
                    let mut disks = matrix_read.disks;
                    disks.push(DiskRequest {
                        path: self.paths.support_dir.clone(),
                        bytes: output,
                    });
                    disks
                },
            },
            &check,
        )?;
        if self
            .db
            .publication_metadata_plan()?
            .with_config_file(&self.paths.config_path)?
            != plan.catalog
        {
            bail!(
                "correlation metadata catalog/configuration plan changed during admission; retry"
            );
        }
        let bounded = self.db.with_inspection_limits(plan.catalog.limits)?;
        bounded.append_event("corr", None, "metadata resources admitted", serde_json::json!({
            "model":"correlation-metadata-v1","attempt_id":self.attempt,"memory_bytes":memory,"output_bytes":output,
        }))?;
        self.execute(
            &plan,
            &bounded,
            &producer::Budget {
                json_bytes: plan.catalog.limits.max_json_bytes,
                table_memory_bytes: table_memory,
                output_bytes: output,
            },
        )
    }
    /// Prepare within a small fixed envelope without opening the compute pool,
    /// when inputs are small enough; `None` when they are not.
    fn try_small(&self) -> Result<Option<Prepared>> {
        // A fixed startup envelope permits verified small reuse with an
        // unavailable compute pool. It never invokes native model construction.
        let config_bytes =
            rnaa_core::util::json_size_checked(self.config, &|| self.db.check_job())?;
        let possible_small = config_bytes <= 16 * 1024
            && std::fs::metadata(&self.paths.config_path)?.len() <= 16 * 1024
            && std::fs::metadata(self.paths.samplesheet_path())?.len() <= SMALL_JSON
            && std::fs::metadata(self.matrix)?.len() <= SMALL_MATRIX_BYTES;
        let initial = if possible_small {
            match self.capture(true, None) {
                Ok(plan) => Some(plan),
                Err(error) if startup_envelope_exceeded(&error) => None,
                Err(error) => return Err(error),
            }
        } else {
            None
        };
        if let Some(initial) = initial {
            let header_memory = initial.header.as_ref().map_or(0, |h| h.memory_bytes());
            let inputs_memory = initial
                .table
                .memory_bytes()
                .checked_add(header_memory)
                .context("metadata input estimate overflow")?;
            if initial.config_bytes <= 16 * 1024
                && initial
                    .catalog
                    .limits
                    .config_file_bytes
                    .is_some_and(|n| n <= 16 * 1024)
                && initial.catalog.limits.max_json_bytes <= 768 * 1024
                && inputs_memory <= 2 * 1024 * 1024
                && initial.table.source().bytes <= SMALL_JSON
            {
                let bounded = self.db.with_inspection_limits(GenerationInspectionLimits {
                    max_json_bytes: SMALL_JSON,
                    max_catalog_rows: 1024,
                    max_tree_entries: 4096,
                    max_tree_depth: 64,
                    config_file_bytes: initial.catalog.limits.config_file_bytes,
                })?;
                let result = self.execute(
                    &initial,
                    &bounded,
                    &producer::Budget {
                        json_bytes: SMALL_JSON,
                        table_memory_bytes: 12 * 1024 * 1024,
                        output_bytes: 4 * 1024 * 1024,
                    },
                );
                match result {
                    Ok(prepared) => return Ok(Some(prepared)),
                    Err(error) if startup_envelope_exceeded(&error) => {
                        self.db.check_job()?;
                        tracing::debug!(error=%error, "correlation metadata requires an admitted envelope");
                    }
                    Err(error) => return Err(error),
                }
            }
        }
        Ok(None)
    }
    fn execute(&self, plan: &Plan, db: &Database, budget: &producer::Budget) -> Result<Prepared> {
        db.check_job()?;
        let prepared = if self.producer {
            let (sheet, source, matrix) = producer::prepare(self, db, &plan.table, budget)?;
            Prepared {
                sheet,
                source,
                matrix,
                runs: None,
            }
        } else {
            let header = plan
                .header
                .as_ref()
                .context("custom matrix header plan missing")?;
            let columns = header.samples_checked(&|| db.check_job())?;
            let custom = custom_matrix::prepare_checked(
                crate::context::StageCtx::new(self.paths, db, self.config),
                self.runs,
                &columns,
                self.staging,
                &plan.table,
                custom_matrix::Limits {
                    output_bytes: budget.output_bytes,
                    memory_bytes: budget.table_memory_bytes,
                },
            )?;
            Prepared {
                sheet: custom.sheet,
                source: custom.source,
                matrix: header.source().clone(),
                runs: Some(custom.runs),
            }
        };
        if !prepared.source.matches_file_checked(&|| db.check_job())?
            || !prepared.matrix.matches_file_checked(&|| db.check_job())?
        {
            bail!("correlation source changed during metadata preparation");
        }
        Ok(prepared)
    }
}

fn startup_envelope_exceeded(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        let text = cause.to_string();
        (text.contains("inspection") && text.contains("limit"))
            || text.contains("DE descriptor exceeds its admitted byte limit")
            || text.contains("metadata input exceeds its admitted encoded-byte limit")
            || text.contains("matrix input exceeds its bounded startup byte limit")
            || text.contains("admitted decoded-memory allowance")
            || text.contains("output exceeded its reserved byte limit")
    })
}

/// Table memory, total memory and output bytes for admitted preparation.
fn estimates(plan: &Plan, matrix_memory: u64) -> Result<(u64, u64, u64)> {
    let table_memory = plan
        .table
        .memory_bytes()
        .checked_mul(4)
        .and_then(|n| n.checked_add(plan.catalog.memory_bytes))
        .context("metadata table estimate overflow")?;
    let memory = table_memory
        .checked_add(plan.catalog.memory_bytes)
        .and_then(|n| n.checked_add(plan.config_bytes.checked_mul(128)?))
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
