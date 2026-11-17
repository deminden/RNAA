//! Strict module admission, bounded graph/PCA work and owned local thread budget.
use super::super::{limits::CorrelationLimits, prepared::Prepared};
use super::{
    MODULE_ALGORITHM_VERSION, ModuleGseaParams, admission, graph,
    output::Tables,
    pca::standardized_module_score_checked,
    plan::{ModuleGseaPlan, preflight_module_gsea_checked},
    ranking::t_score,
};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact, ProjectPaths, StageManifest,
    model::{AdjustedMatrix, CorrelationMethod},
    util::now_rfc3339,
};
use rsfgsea::prelude::{RankedList, ScoreType, fgsea};
use serde_json::json;
use std::{collections::BTreeMap, fs, path::PathBuf};

pub fn validate_module_gsea(
    matrix: &AdjustedMatrix,
    params: &ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
) -> Result<()> {
    let plan = preflight_module_gsea_checked(matrix, params, limits, threads, &|| Ok(()))?;
    validate_module_gsea_plan_checked(matrix, &plan, &|| Ok(()))
}

pub fn run_module_gsea(
    matrix: &AdjustedMatrix,
    paths: &ProjectPaths,
    project_id: &str,
    params: &ModuleGseaParams,
) -> Result<Vec<PathBuf>> {
    run_module_gsea_with_limits(
        matrix,
        paths,
        project_id,
        params,
        CorrelationLimits::default(),
        1,
    )
}

pub fn run_module_gsea_with_limits(
    matrix: &AdjustedMatrix,
    paths: &ProjectPaths,
    project_id: &str,
    params: &ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
) -> Result<Vec<PathBuf>> {
    let plan = preflight_module_gsea_checked(matrix, params, limits, threads, &|| Ok(()))?;
    run_module_gsea_with_plan_checked(matrix, paths, project_id, &plan, &|| Ok(()))
}

pub fn validate_module_gsea_plan_checked(
    matrix: &AdjustedMatrix,
    plan: &ModuleGseaPlan,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    admission::load(&matrix.matrix_path, plan, check).map(|_| ())
}

pub fn run_module_gsea_with_plan_checked(
    matrix: &AdjustedMatrix,
    paths: &ProjectPaths,
    project_id: &str,
    plan: &ModuleGseaPlan,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<Vec<PathBuf>> {
    let started_at = now_rfc3339();
    let (data, pathways, admission) = admission::load(&matrix.matrix_path, plan, check)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(plan.threads)
        .build()
        .context("failed to build module thread pool")?;
    let execute = Execution {
        data,
        pathways,
        admission,
        inputs: plan.inputs.to_vec(),
        started_at,
        paths,
        project_id,
        params: &plan.params,
        limits: plan.limits,
        threads: plan.threads,
        check,
    };
    pool.install(|| execute.run())
}

struct Execution<'a> {
    data: rnaa_formats::matrix::MatrixData,
    pathways: Vec<rsfgsea::prelude::Pathway>,
    admission: admission::Admission,
    inputs: Vec<ManifestArtifact>,
    started_at: String,
    paths: &'a ProjectPaths,
    project_id: &'a str,
    params: &'a ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
    check: &'a (dyn Fn() -> Result<()> + Sync),
}
impl Execution<'_> {
    fn run(self) -> Result<Vec<PathBuf>> {
        let Self {
            data,
            pathways,
            admission,
            inputs,
            started_at,
            paths,
            project_id,
            params,
            limits,
            threads,
            check,
        } = self;

        check()?;
        let rows = data
            .values
            .iter()
            .map(|row| {
                check()?;
                Ok(row.clone())
            })
            .collect::<Result<Vec<_>>>()?;
        let prepared = Prepared::new_checked(rows, CorrelationMethod::Spearman, &check)?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()?;
        let (modules, graph_statistics) = graph::detect(
            &prepared,
            params.min_module_size,
            params.neighbors,
            limits.block_rows,
            &pool,
            &check,
        )?;
        if graph_statistics.largest_component * 2 > data.row_ids.len() {
            tracing::warn!(
                largest = graph_statistics.largest_component,
                genes = data.row_ids.len(),
                "one module graph component holds more than half of the genes; modules may be chained. Consider fewer --module-neighbors"
            );
        }
        if modules.is_empty() {
            bail!(
                "no modules detected with min size {}; reduce module-min-size",
                params.min_module_size
            );
        }
        let directory = paths.corr_project_dir(project_id);
        fs::create_dir_all(&directory)?;
        let budget = super::output::OutputBudget::new(admission.output_bytes.try_into()?, "module");
        let mut tables = Tables::open(&directory, &data.col_ids, &budget, check)?;
        let mut diagnostics = Vec::new();
        let over_representation = super::ora::Index::new(&pathways, admission.eligible_genes);
        let mut hits = Vec::new();
        let mut sizes = Vec::new();
        for (index, module) in modules.iter().enumerate() {
            check()?;
            let id = format!("M{:04}", index + 1);
            let rows = module
                .members
                .iter()
                .map(|&gene| {
                    check()?;
                    Ok(data.values[gene].clone())
                })
                .collect::<Result<Vec<_>>>()?;
            let score = standardized_module_score_checked(&rows, &check)
                .with_context(|| format!("PCA failed for module {id}"))?;
            tables.module(&id, module, &data, &score, params.top_genes)?;
            let correlations = prepared.correlations_with_checked(&score.values, &check)?;
            let mut genes = Vec::new();
            let mut scores = Vec::new();
            for (gene, &r) in data.row_ids.iter().zip(&correlations) {
                check()?;
                if !r.is_finite() {
                    continue;
                }
                let t = t_score(
                    r,
                    params.degrees_of_freedom.unwrap_or(data.col_ids.len() - 2),
                );
                tables.rank(&id, gene, r, t)?;
                genes.push(gene.clone());
                scores.push(t);
            }
            if genes.len() != admission.eligible_genes {
                bail!("module score produced an undefined correlation for a nonconstant gene");
            }
            check()?;
            let results = fgsea(
                &RankedList::new(genes, scores),
                &pathways,
                Some(params.permutations),
                0,
                params.seed,
                admission.pathway_min_size,
                admission.pathway_max_size,
                1e-50,
                ScoreType::Std,
                1.0,
            );
            check()?;
            if results.len() != pathways.len() {
                bail!("enrichment omitted an admitted pathway for module {id}");
            }
            tables.enrichment(&id, module.members.len(), &results)?;
            hits.extend(
                over_representation.module(
                    index as u32,
                    module
                        .members
                        .iter()
                        .map(|&gene| data.row_ids[gene].as_str()),
                    module.members.len(),
                ),
            );
            sizes.push(module.members.len());
            diagnostics.push(json!({"module_id":id,"module_size":module.members.len(),"reported_genes":params.top_genes.min(module.members.len()),"variance_explained":score.variance_explained,"leading_multiplicity":score.leading_multiplicity,"orientation":score.orientation}));
        }
        for input in &inputs {
            if !input.matches_file_checked(&check)? {
                bail!("module input changed during computation");
            }
        }
        let names = pathways
            .iter()
            .map(|pathway| pathway.name.as_str())
            .collect::<Vec<_>>();
        let mut outputs = tables.finish(
            &hits,
            sizes.len() * pathways.len(),
            &names,
            &sizes,
            &over_representation,
            check,
        )?;
        let manifest_path = directory.join("module_fgsea_manifest.json");
        let manifest = StageManifest {
            schema_version:1,stage:"module_gsea".into(),id:project_id.into(),started_at,finished_at:now_rfc3339(),
            parameters:json!({"algorithm_version":MODULE_ALGORITHM_VERSION,"method":"spearman","neighbor_k":params.neighbors,
                "score_policy":"standardized_full_component_pca_v1","score_variance":"unit_sample_variance",
                "tied_eigenspace_policy":"first_nonzero_canonical_sample_projection_v1",
                "rank_policy":"omit_undefined_and_cap_abs_r_at_1_minus_1e_7_v1",
                "over_representation":"hypergeometric_upper_tail_bh_over_all_module_pathway_tests_v1",
                "preranked_global_adjustment":"bh_over_all_module_pathway_tests_v1",
                "t_degrees_of_freedom":params.degrees_of_freedom.unwrap_or(data.col_ids.len().saturating_sub(2)),
                "connectivity_rank_policy":"round_to_1e_minus_10_then_input_gene_order_v1",
                "top_genes_per_module":params.top_genes,"min_module_size":params.min_module_size,
                "permutations":params.permutations,"seed":params.seed,"threads":threads.max(1),"limits":limits,
                "admission":admission,"graph_statistics":graph_statistics,"modules":diagnostics}),
            tool_versions:BTreeMap::from([("mincorr".into(),crate::engines::MINCORR_REVISION.into()),("rsfgsea".into(),crate::engines::RSFGSEA.into())]),
            input_artifacts:inputs, output_artifacts:outputs.iter().map(|path| ManifestArtifact::snapshot_checked("MODULE_GSEA_OUTPUT",path,&check)).collect::<Result<_>>()?,
            notes:vec!["Full modules are connected components of mutual positive Spearman top-20 neighbours. Reporting limits do not affect membership or PCA scores.".into()],
        };
        rnaa_core::util::publish_file(&manifest_path, |staged| {
            let mut output = budget.writer(fs::File::create(staged)?, check);
            serde_json::to_writer_pretty(&mut output, &manifest)?;
            std::io::Write::flush(&mut output)?;
            check()
        })?;
        outputs.push(manifest_path);
        Ok(outputs)
    }
}
