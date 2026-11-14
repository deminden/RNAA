use super::*;
use crate::analysis::converted_matrix::{self, Operation};
use rnaa_core::generations::GenerationMetadataPlan;
use rnaa_stages::matrix_source::MatrixSource;

#[derive(serde::Serialize)]
struct Inspection {
    inputs: CorrelationRequestInputs,
    catalog: GenerationMetadataPlan,
}
#[derive(serde::Serialize)]
struct Plan {
    inspection: Inspection,
    preparation: Option<CorrelationModelPreparationPlan>,
    memory: u64,
    output: u64,
    snapshot: u64,
    observations: u64,
}
struct Output {
    request: AnalysisRequest<CorrOptions>,
    db: Database,
    bounds: ReuseBounds,
    snapshot: u64,
}
struct Model<'a, 'b> {
    inputs: &'a Inputs<'b>,
    db: &'a Database,
    paths: &'a ProjectPaths,
}
impl Operation for Model<'_, '_> {
    type Inspection = Inspection;
    type Plan = Plan;
    type Output = Output;
    fn label(&self) -> &'static str {
        "model"
    }
    fn control_bytes(&self) -> Result<u64> {
        converted_matrix::control_bytes(
            &(
                self.inputs.config,
                self.inputs.modules.map(|module| {
                    (
                        &module.gmt_path,
                        module.top_genes,
                        module.min_module_size,
                        module.permutations,
                        module.seed,
                        module.pathway_min_size,
                        module.pathway_max_size,
                    )
                }),
                self.inputs.matrix,
                self.inputs.sheet,
                self.inputs.annotation,
                self.inputs.attempt,
                self.inputs.matrix_bytes,
                self.inputs.source_bytes,
            ),
            self.db,
        )
    }
    fn inspect(&self, source: MatrixSource<'_>) -> Result<Inspection> {
        let checks = self.db.with_job_check_session()?;
        let check = || checks.check_job();
        if self
            .inputs
            .matrix_bytes
            .is_some_and(|bytes| bytes != source.identity().bytes)
        {
            bail!("correlation matrix size changed before converted admission");
        }
        Ok(Inspection {
            inputs: CorrelationRequestInputs::capture_read_source_checked(
                source,
                self.inputs.sheet,
                self.inputs.annotation,
                self.inputs.config,
                self.inputs.modules,
                &check,
            )?,
            catalog: self
                .db
                .publication_metadata_plan()?
                .with_config_file(&self.paths.config_path)?,
        })
    }
    fn planning_request(
        &self,
        input: &Inspection,
        source: MatrixSource<'_>,
    ) -> Result<Option<ResourceRequest>> {
        input
            .inputs
            .model_inputs()
            .map(|input| {
                let mut request = source.inspection_request()?;
                request.memory_bytes = request
                    .memory_bytes
                    .checked_add(input.input_memory_bytes())
                    .context("converted model planning memory overflow")?;
                Ok(request)
            })
            .transpose()
    }
    fn plan(&self, inspection: Inspection, source: MatrixSource<'_>) -> Result<Plan> {
        let checks = self.db.with_job_check_session()?;
        let check = || checks.check_job();
        let preparation = inspection
            .inputs
            .model_inputs()
            .map(|input| {
                CorrelationModelPreparationPlan::capture_read_source_checked(
                    input,
                    source,
                    &self.inputs.config.corr.model,
                    &self.inputs.config.metadata,
                    CorrelationModelLimits::from_config(&self.inputs.config.corr)?,
                    &check,
                )
            })
            .transpose()?;
        let input = preparation.as_ref().map_or(0, |p| p.input_memory_bytes());
        let expansion = preparation
            .as_ref()
            .map_or(0, |p| p.expansion().memory_bytes);
        let config = rnaa_core::util::json_size_checked(self.inputs.config, &check)?;
        let metadata = inspection
            .inputs
            .inputs()
            .iter()
            .find(|input| input.kind == "METADATA")
            .context("converted correlation metadata witness missing")?
            .bytes;
        let calculate = || -> Option<(u64, u64, u64, u64)> {
            let memory = config
                .checked_mul(128)?
                .checked_add(input.checked_mul(2)?)?
                .checked_add(expansion.checked_mul(4)?)?
                .checked_add(inspection.catalog.memory_bytes)?;
            let snapshot = (64 * 1024_u64)
                .checked_add(config.checked_mul(16)?)?
                .checked_add(input.checked_mul(4)?)?
                .checked_add(expansion.checked_mul(4)?)?;
            let observations = self.inputs.source_bytes.checked_add(metadata)?;
            let output = (16 * 1024 * 1024_u64)
                .checked_add(snapshot)?
                .checked_add(observations.checked_mul(2)?)?;
            Some((memory, snapshot, output, observations))
        };
        let (memory, snapshot, output, observations) =
            calculate().context("converted model resource estimate overflow")?;
        Ok(Plan {
            inspection,
            preparation,
            memory,
            snapshot,
            output,
            observations,
        })
    }
    fn execution_request(&self, plan: &Plan, source: MatrixSource<'_>) -> Result<ResourceRequest> {
        let mut request = source.inspection_request()?;
        request.memory_bytes = request
            .memory_bytes
            .checked_add(plan.memory)
            .context("converted model and decoder memory overflow")?;
        request.disks.push(DiskRequest {
            path: self.paths.root.clone(),
            bytes: plan.output,
        });
        Ok(request)
    }
    fn execute(&self, plan: &Plan, source: MatrixSource<'_>) -> Result<Output> {
        let checks = self.db.with_job_check_session()?;
        let request = plan.inspection.inputs.prepare_read_source_checked(
            source,
            self.inputs.config,
            self.inputs.modules,
            plan.preparation.as_ref(),
            &|| checks.check_job(),
        )?;
        Ok(Output {
            request,
            db: self
                .db
                .with_inspection_limits(plan.inspection.catalog.limits)?,
            bounds: ReuseBounds {
                json_bytes: plan.inspection.catalog.limits.max_json_bytes,
                observation_bytes: plan.observations,
            },
            snapshot: plan.snapshot,
        })
    }
    fn retained_request(&self, plan: &Plan, _: &Output) -> Result<ResourceRequest> {
        // The returned design/request stays owned through bind/reconcile/freeze.
        // Private matrix copies and read pins have already been released.
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: plan.memory,
            disks: vec![DiskRequest {
                path: self.paths.root.clone(),
                bytes: plan.output,
            }],
        })
    }
}

pub(super) fn try_prepare(
    inputs: &Inputs<'_>,
    resources: &ExecutionResources,
    db: &Database,
    paths: &ProjectPaths,
) -> Result<Option<Prepared>> {
    let operation = Model { inputs, db, paths };
    Ok(
        converted_matrix::run(&operation, inputs.matrix, resources, paths, db)?.map(|output| {
            Prepared {
                request: output.value.request,
                db: output.value.db,
                bounds: output.value.bounds,
                max_snapshot_bytes: output.value.snapshot,
                reservation: output.work,
            }
        }),
    )
}
