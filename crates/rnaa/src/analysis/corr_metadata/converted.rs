use super::*;
use crate::analysis::converted_matrix::{self, Operation, Retained};
use rnaa_stages::matrix_source::MatrixSource;

#[derive(serde::Serialize)]
struct HeaderPlan {
    table: MetadataInputPlan,
    header: CorrelationHeaderPlan,
    catalog: GenerationMetadataPlan,
    config_bytes: u64,
    table_memory: u64,
    memory: u64,
    output: u64,
}
struct Header<'a, 'b> {
    inputs: &'a Inputs<'b>,
}
impl Operation for Header<'_, '_> {
    type Inspection = HeaderPlan;
    type Plan = HeaderPlan;
    type Output = Prepared;
    fn label(&self) -> &'static str {
        "header"
    }
    fn control_bytes(&self) -> Result<u64> {
        converted_matrix::control_bytes(
            &(
                self.inputs.config,
                self.inputs.runs,
                self.inputs.reference,
                &self.inputs.eligibility.eligible,
                self.inputs.matrix,
                self.inputs.staging,
                self.inputs.attempt,
                self.inputs.producer,
            ),
            self.inputs.db,
        )
    }
    fn inspect(&self, source: MatrixSource<'_>) -> Result<HeaderPlan> {
        let db = self.inputs.db.with_job_check_session()?;
        let check = || db.check_job();
        let table = MetadataInputPlan::capture_checked(
            &self.inputs.paths.samplesheet_path(),
            None,
            &check,
        )?;
        let header = CorrelationHeaderPlan::capture_read_source_checked(source, &check)?;
        if header.memory_bytes()
            > rnaa_stages::design::CorrelationModelLimits::from_config(&self.inputs.config.corr)?
                .max_expansion_bytes
        {
            bail!("correlation matrix header exceeds its declared decoded-memory allowance");
        }
        let catalog = db
            .publication_metadata_plan()?
            .with_config_file(&self.inputs.paths.config_path)?;
        let config_bytes = rnaa_core::util::json_size_checked(self.inputs.config, &check)?;
        let calculate = || -> Option<(u64, u64, u64)> {
            let table_memory = table
                .memory_bytes()
                .checked_mul(4)?
                .checked_add(catalog.memory_bytes)?;
            let memory = table_memory
                .checked_add(catalog.memory_bytes)?
                .checked_add(config_bytes.checked_mul(128)?)?
                .checked_add(header.memory_bytes().checked_mul(2)?)?;
            let output = table
                .output_bytes()
                .checked_add(catalog.limits.max_json_bytes.checked_mul(2)?)?
                .checked_add(16 * 1024 * 1024)?;
            Some((table_memory, memory, output))
        };
        let (table_memory, memory, output) =
            calculate().context("converted header preparation estimate overflow")?;
        Ok(HeaderPlan {
            table,
            header,
            catalog,
            config_bytes,
            table_memory,
            memory,
            output,
        })
    }
    fn planning_request(
        &self,
        _: &HeaderPlan,
        _: MatrixSource<'_>,
    ) -> Result<Option<ResourceRequest>> {
        Ok(None)
    }
    fn plan(&self, input: HeaderPlan, _: MatrixSource<'_>) -> Result<HeaderPlan> {
        Ok(input)
    }
    fn execution_request(
        &self,
        plan: &HeaderPlan,
        source: MatrixSource<'_>,
    ) -> Result<ResourceRequest> {
        let mut request = source.inspection_request()?;
        request.memory_bytes = request
            .memory_bytes
            .checked_add(plan.memory)
            .context("converted header decoder memory overflow")?;
        request.disks.push(DiskRequest {
            path: self.inputs.paths.support_dir.clone(),
            bytes: plan.output,
        });
        Ok(request)
    }
    fn execute(&self, plan: &HeaderPlan, source: MatrixSource<'_>) -> Result<Prepared> {
        let inputs = self.inputs;
        let db = inputs
            .db
            .with_inspection_limits(plan.catalog.limits)?
            .with_job_check_session()?;
        let columns = plan
            .header
            .samples_read_source_checked(source, &|| db.check_job())?;
        let prepared = if inputs.producer {
            let (sheet, original, matrix) = producer::prepare(
                inputs.paths,
                &db,
                inputs.config,
                inputs.eligibility,
                inputs.reference_guard,
                inputs.reference,
                inputs.runs,
                inputs.staging,
                &plan.table,
                &producer::Budget {
                    json_bytes: plan.catalog.limits.max_json_bytes,
                    table_memory_bytes: plan.table_memory,
                    output_bytes: plan.output,
                },
            )?;
            Prepared {
                sheet,
                source: original,
                matrix,
                runs: None,
            }
        } else {
            let custom = custom_matrix::prepare_checked(
                &db,
                inputs.paths,
                inputs.config,
                inputs.runs,
                &columns,
                inputs.staging,
                &plan.table,
                plan.output,
                plan.table_memory,
            )?;
            Prepared {
                sheet: custom.sheet,
                source: custom.source,
                matrix: plan.header.source().clone(),
                runs: Some(custom.runs),
            }
        };
        if prepared.matrix != source.identity()
            || !prepared.source.matches_file_checked(&|| db.check_job())?
            || !prepared.matrix.matches_file_checked(&|| db.check_job())?
        {
            bail!("correlation source changed during converted metadata preparation");
        }
        Ok(prepared)
    }
    fn retained_request(&self, _: &HeaderPlan, _: &Prepared) -> Result<ResourceRequest> {
        // custom_matrix returns only a cloned subset of the input run records;
        // the runner's control allowance already covers that complete cohort.
        // Catalog/table decodes and private matrix copies have ended here.
        Ok(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: 128 * 1024,
            disks: vec![],
        })
    }
}

pub(super) fn prepare(
    inputs: &Inputs<'_>,
    resources: &ExecutionResources,
) -> Result<Option<Retained<Prepared>>> {
    converted_matrix::run(
        &Header { inputs },
        inputs.matrix,
        resources,
        inputs.paths,
        inputs.db,
    )
}
