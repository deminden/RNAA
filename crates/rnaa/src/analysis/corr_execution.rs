//! Native correlation selection, adjustment, network, modules and annotation.
use crate::analysis::annotations::annotate_corr_outputs;
use crate::analysis::geneset::{materialize_geneset_matrix, parse_output_mode};
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    model::CorrelationMethod,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::{
    analysis_request::FrozenCorrelationRequest,
    corr::{CorrelationLimits, MinCorrCorrelator, ModuleGseaParams},
};
use std::path::{Path, PathBuf};

pub(super) struct Inputs<'a> {
    pub paths: &'a ProjectPaths,
    pub matrix: &'a Path,
    pub metadata: &'a Path,
    pub request: &'a FrozenCorrelationRequest,
    pub config: &'a ProjectConfig,
    pub modules: Option<&'a ModuleGseaParams>,
    pub annotation: Option<&'a Path>,
    pub resources: &'a ExecutionResources,
    pub db: &'a Database,
    pub threads: usize,
}
impl Inputs<'_> {
    pub fn run(self) -> Result<(Vec<PathBuf>, Vec<rnaa_core::ManifestArtifact>)> {
        let Self {
            paths,
            matrix: matrix_path,
            metadata: frozen_metadata,
            request: frozen_request,
            config,
            modules: module_params,
            annotation,
            resources,
            db,
            threads,
        } = self;
        let (selected_matrix, selected_witness) = materialize_geneset_matrix(
            paths,
            matrix_path,
            &config.corr.geneset,
            resources,
            db,
            frozen_request.inputs(),
        )?;
        let mut witnesses = selected_witness.into_iter().collect::<Vec<_>>();
        let adjusted = super::corr_adjustment::adjust_frozen(
            resources,
            &selected_matrix,
            frozen_metadata,
            frozen_request,
            &config.metadata,
            paths,
            db,
        )?;
        let module_limits = CorrelationLimits::from(&config.corr);
        // Residualised inputs test partial correlations; otherwise `n - 2`.
        let degrees_of_freedom = (config.corr.adjust == "residualize")
            .then(|| {
                rnaa_stages::corr::correlation_degrees_of_freedom(
                    &paths.corr_dir.join("model_design.json"),
                )
            })
            .transpose()?;
        let module_params = module_params.map(|params| ModuleGseaParams {
            degrees_of_freedom,
            ..params.clone()
        });
        let module_params = module_params.as_ref();
        let module_plan = module_params
            .map(|params| {
                super::corr_modules::inspect_and_validate(
                    resources,
                    &adjusted,
                    params,
                    module_limits,
                    threads,
                    db,
                )
            })
            .transpose()?;
        let mut outputs = network(
            crate::context::StageCtx::new(paths, db, config),
            resources,
            threads,
            &adjusted,
            module_limits,
            degrees_of_freedom,
        )?;
        if let Some((params, plan)) = module_params.zip(module_plan.as_ref()) {
            let context = || {
                format!(
                    "module enrichment failed for gmt {}",
                    params.gmt_path.display()
                )
            };
            let module_outputs = super::corr_modules::run(resources, &adjusted, paths, db, plan)
                .with_context(context)?;
            outputs.extend(module_outputs);
        }
        if let Some(annotation_path) = annotation {
            let (annotated, receipts) =
                annotate_corr_outputs(&outputs, annotation_path, resources, db)?;
            outputs.extend(annotated);
            witnesses.extend(receipts);
        }
        outputs.push(adjusted.matrix_path.clone());
        if config.corr.adjust == "residualize" {
            outputs.push(paths.corr_dir.join("model_design.json"));
        }
        Ok((outputs, witnesses))
    }
}

/// Compute the network under its own claim, released before modules run.
fn network(
    ctx: crate::context::StageCtx<'_>,
    resources: &ExecutionResources,
    threads: usize,
    adjusted: &rnaa_core::model::AdjustedMatrix,
    module_limits: CorrelationLimits,
    degrees_of_freedom: Option<usize>,
) -> Result<Vec<PathBuf>> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    let input_admission =
        rnaa_stages::matrix_io::MatrixReadAdmission::capture(&adjusted.matrix_path)?;
    let preparation = resources.reserve("prepare-network", input_admission.request()?, &|| {
        db.check_job()
    })?;
    let network_input = input_admission.snapshot_checked("ADJUSTED_MATRIX", &|| db.check_job())?;
    let method = config.corr.method.parse::<CorrelationMethod>()?;
    let output_mode = parse_output_mode(&config.corr.output)?;
    let estimate = module_limits.preflight_source_checked(
        &network_input,
        method,
        &output_mode,
        threads,
        &|| db.check_job(),
    )?;
    let memory_bytes = u64::try_from(
        estimate
            .working_bytes
            .checked_add(64 * 1024 * 1024)
            .context("correlation memory estimate overflow")?,
    )
    .context("correlation memory estimate exceeds resource accounting")?;
    let output_bytes = u64::try_from(estimate.output_bytes)
        .context("correlation output estimate exceeds resource accounting")?;
    // Never wait for the larger claim while holding the preliminary CPU claim.
    drop(preparation);
    let network = resources.reserve(
        "network",
        ResourceRequest {
            cpu_threads: threads as u64,
            memory_bytes,
            disks: {
                let mut disks = rnaa_stages::matrix_io::scratch_disks(&network_input);
                disks.push(DiskRequest {
                    path: paths.corr_dir.clone(),
                    // Edge statistics stage the table once before the final copy.
                    bytes: if rnaa_stages::corr::edge_statistics_apply(method, &output_mode) {
                        output_bytes.saturating_mul(2)
                    } else {
                        output_bytes
                    },
                });
                disks
            },
        },
        &|| db.check_job(),
    )?;
    let mut correlator = MinCorrCorrelator
        .with_limits(CorrelationLimits::from(&config.corr))
        .with_admission(estimate)
        .with_input_witness(network_input);
    if let Some(df) = degrees_of_freedom {
        correlator = correlator.with_degrees_of_freedom(df);
    }
    let outputs = correlator.correlate_checked(
        adjusted,
        rnaa_stages::corr::CorrelationSpec {
            method,
            output: &output_mode,
            threads,
        },
        paths,
        db.project_id(),
        &|| db.check_job(),
    )?;
    drop(network);
    Ok(outputs)
}
