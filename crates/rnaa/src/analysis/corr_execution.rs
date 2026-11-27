//! Native correlation selection, adjustment, network, modules and annotation.
use crate::analysis::annotations::annotate_corr_outputs;
use crate::analysis::geneset::materialize_geneset_matrix;
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_stages::{
    analysis_request::{FrozenCorrelationRequest, required_input},
    corr::{
        CorrelationInput, CorrelationLimits, CorrelationPlan, CorrelationSpec, ProducedTables,
        preflight_module_gsea,
    },
};
use rnaa_storage::{
    ManifestArtifact,
    config::CorrModuleConfig,
    generations::{Generation, GenerationMetadataPlan},
    model::ArtifactKind,
    resources::ResourceRequest,
};
use std::path::Path;

pub(super) struct Inputs<'a> {
    pub ctx: StageCtx<'a>,
    pub matrix: &'a Path,
    pub metadata: &'a Path,
    pub request: &'a FrozenCorrelationRequest,
    pub modules: Option<&'a CorrModuleConfig>,
    pub annotation: Option<&'a Path>,
    pub generation: &'a Generation,
    pub threads: usize,
}
impl Inputs<'_> {
    pub fn run(self) -> Result<ProducedTables> {
        let Self {
            ctx,
            matrix: matrix_path,
            metadata: frozen_metadata,
            request: frozen_request,
            modules: module_params,
            annotation,
            generation,
            threads,
        } = self;
        let StageCtx {
            project: ProjectCtx { paths, config, .. },
            fence,
            ..
        } = ctx;
        let (selected_matrix, selected_witness) = materialize_geneset_matrix(
            ctx,
            matrix_path,
            &config.corr.geneset,
            frozen_request.inputs(),
            Some(generation),
            super::inputs::admission_process_overhead(),
        )?;
        let mut witnesses = selected_witness.into_iter().collect::<Vec<_>>();
        let (adjusted, degrees_of_freedom) = super::corr_adjustment::adjust(
            ctx,
            &selected_matrix,
            frozen_metadata,
            frozen_request,
            super::inputs::admission_process_overhead(),
        )?;
        let model = degrees_of_freedom.map(|_| paths.corr_dir.join("model_design.json"));
        generation.protect_payload_files(
            std::iter::once(adjusted.as_path()).chain(model.as_deref()),
            fence,
        )?;
        let modules = module_params
            .map(|params| {
                required_input(frozen_request.inputs(), "PATHWAYS").map(|input| (params, input))
            })
            .transpose()?;
        let ProducedTables {
            mut outputs,
            witnesses: produced,
        } = run_stages(
            ctx,
            threads,
            &adjusted,
            modules,
            generation,
            degrees_of_freedom,
        )?;
        witnesses.extend(produced);
        if let Some(annotation_path) = annotation {
            let (annotated, receipts) = annotate_corr_outputs(
                ctx,
                &super::output_paths(&outputs),
                annotation_path,
                generation,
                super::inputs::admission_process_overhead(),
            )?;
            outputs.extend(annotated);
            witnesses.extend(receipts);
        }
        outputs.push((ArtifactKind::AdjustedMatrix, adjusted));
        outputs.extend(model.map(|path| (ArtifactKind::Manifest, path)));
        Ok(ProducedTables { outputs, witnesses })
    }
}

/// Plan from one adjusted-matrix witness and execute stages under separate claims.
fn run_stages(
    ctx: StageCtx<'_>,
    threads: usize,
    adjusted: &Path,
    modules: Option<(&CorrModuleConfig, &ManifestArtifact)>,
    generation: &Generation,
    degrees_of_freedom: Option<usize>,
) -> Result<ProducedTables> {
    let StageCtx {
        project: ProjectCtx { paths, db, config },
        resources,
        fence,
    } = ctx;
    let input_admission = rnaa_stages::matrix_io::MatrixReadAdmission::capture(adjusted)?;
    // Residualization can leave pages resident. Keep headroom for decoder
    // buffers and catalog reads even when those pages fill the process allowance.
    let resident = rnaa_storage::subprocess::current_process_rss().unwrap_or_default();
    let retained = resident
        .saturating_add(4 * 1024 * 1024)
        .saturating_sub(GenerationMetadataPlan::PROCESS_MEMORY_BYTES);
    let (preparation, network_input) = super::inputs::admit_matrix_inspection(
        ctx,
        input_admission,
        "prepare-network",
        "ADJUSTED_MATRIX",
        retained,
        "correlation preparation memory overflow",
    )?;
    let method = *config.corr.method.value();
    let output_mode = *config.corr.output.value();
    let limits = CorrelationLimits::from(&config.corr);
    let plan = CorrelationPlan::capture(
        CorrelationInput::Verified(network_input),
        limits,
        CorrelationSpec {
            method,
            output: &output_mode,
            threads,
        },
        fence,
    )?;
    let estimate = plan.estimate();
    let memory_bytes = u64::try_from(
        estimate
            .working_bytes
            .checked_add(GenerationMetadataPlan::PROCESS_MEMORY_BYTES.into())
            .context("correlation memory estimate overflow")?,
    )
    .context("correlation memory estimate exceeds resource accounting")?;
    let output_bytes = u64::try_from(estimate.output_bytes)
        .context("correlation output estimate exceeds resource accounting")?;
    let disk_bytes = if rnaa_stages::corr::edge_statistics_apply(method, &output_mode) {
        // The scratch edge table coexists with the admitted pair sort files.
        output_bytes
            .checked_add(
                estimate
                    .edge_tsv_bytes
                    .context("missing sparse scratch estimate")?,
            )
            .and_then(|tables| tables.checked_add(u64::try_from(estimate.pair_scratch_bytes).ok()?))
            .context("correlation scratch estimate exceeds resource accounting")?
    } else {
        output_bytes
    };
    let module_plan = modules
        .map(|(params, pathways)| {
            preflight_module_gsea(
                plan.source(),
                pathways,
                params,
                limits,
                threads,
                degrees_of_freedom,
                fence,
            )
            .map(|plan| (plan, params))
        })
        .transpose()?;
    drop(preparation);
    // Reject invalid or changed pathways before computing the network.
    let module_outputs = if let Some((plan, params)) = module_plan {
        super::corr_modules::run(ctx, &plan, generation).with_context(|| {
            format!(
                "module enrichment failed for gmt {}",
                params.gmt_path.display()
            )
        })?
    } else {
        ProducedTables::default()
    };
    let memory_bytes = memory_bytes
        .checked_add(GenerationMetadataPlan::retained_process_memory(0))
        .context("correlation network memory overflow")?;
    let _network = resources.reserve(
        "network",
        ResourceRequest::on_disk(
            threads as u64,
            memory_bytes,
            paths.corr_dir.clone(),
            disk_bytes,
        ),
        fence,
    )?;
    let mut produced = plan.correlate(
        paths,
        db.project_id(),
        Some(generation),
        degrees_of_freedom,
        fence,
    )?;
    produced.outputs.extend(module_outputs.outputs);
    produced.witnesses.extend(module_outputs.witnesses);
    Ok(produced)
}
