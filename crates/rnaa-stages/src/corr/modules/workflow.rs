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
        let check = self.check;
        check()?;
        let rows = self
            .data
            .values
            .iter()
            .map(|row| {
                check()?;
                Ok(row.clone())
            })
            .collect::<Result<Vec<_>>>()?;
        let prepared = Prepared::new_checked(rows, CorrelationMethod::Spearman, &check)?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads.max(1))
            .build()?;
        let (modules, graph_statistics) = graph::detect(
            &prepared,
            self.params.min_module_size,
            self.params.neighbors,
            self.params
                .community_resolution
                .map(|resolution| resolution.0),
            self.limits.block_rows,
            &pool,
            &check,
        )?;
        if graph_statistics.largest_component * 2 > self.data.row_ids.len() {
            tracing::warn!(
                largest = graph_statistics.largest_component,
                genes = self.data.row_ids.len(),
                "one module graph component holds more than half of the genes; modules may be chained. Consider fewer --module-neighbors"
            );
        }
        if modules.is_empty() {
            bail!(
                "no modules detected with min size {}; reduce module-min-size",
                self.params.min_module_size
            );
        }
        let directory = self.paths.corr_project_dir(self.project_id);
        fs::create_dir_all(&directory)?;
        let budget =
            super::output::OutputBudget::new(self.admission.output_bytes.try_into()?, "module");
        let mut tables = Tables::open(&directory, &self.data.col_ids, &budget, check)?;
        let over_representation =
            super::ora::Index::new(&self.pathways, self.admission.eligible_genes);
        let mut found = Found::default();
        for (index, module) in modules.iter().enumerate() {
            check()?;
            self.module(
                &prepared,
                &over_representation,
                index,
                module,
                &mut tables,
                &mut found,
            )?;
        }
        for input in &self.inputs {
            if !input.matches_file_checked(&check)? {
                bail!("module input changed during computation");
            }
        }
        let names = self
            .pathways
            .iter()
            .map(|pathway| pathway.name.as_str())
            .collect::<Vec<_>>();
        let mut outputs = tables.finish(
            &found.hits,
            found.sizes.len() * self.pathways.len(),
            &names,
            &found.sizes,
            &over_representation,
            check,
        )?;
        let manifest_path = directory.join("module_fgsea_manifest.json");
        let manifest = self.manifest(&outputs, graph_statistics, found.diagnostics)?;
        rnaa_core::util::publish_file(&manifest_path, |staged| {
            let mut output = budget.writer(fs::File::create(staged)?, check);
            serde_json::to_writer_pretty(&mut output, &manifest)?;
            std::io::Write::flush(&mut output)?;
            check()
        })?;
        outputs.push(manifest_path);
        Ok(outputs)
    }

    /// Scores, ranks and tests one module, appending its rows to the tables.
    fn module(
        &self,
        prepared: &Prepared,
        over_representation: &super::ora::Index,
        index: usize,
        module: &graph::Module,
        tables: &mut Tables<'_>,
        found: &mut Found,
    ) -> Result<()> {
        let (data, params, check) = (&self.data, self.params, self.check);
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
        tables.module(&id, module, data, &score, params.top_genes)?;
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
        if genes.len() != self.admission.eligible_genes {
            bail!("module score produced an undefined correlation for a nonconstant gene");
        }
        check()?;
        let results = fgsea(
            &RankedList::new(genes, scores),
            &self.pathways,
            Some(params.permutations),
            0,
            params.seed,
            self.admission.pathway_min_size,
            self.admission.pathway_max_size,
            1e-50,
            ScoreType::Std,
            1.0,
        );
        check()?;
        if results.len() != self.pathways.len() {
            bail!("enrichment omitted an admitted pathway for module {id}");
        }
        tables.enrichment(&id, module.members.len(), &results)?;
        found.hits.extend(
            over_representation.module(
                index as u32,
                module
                    .members
                    .iter()
                    .map(|&gene| data.row_ids[gene].as_str()),
                module.members.len(),
            ),
        );
        found.sizes.push(module.members.len());
        found.diagnostics.push(json!({"module_id":id,"module_size":module.members.len(),"reported_genes":params.top_genes.min(module.members.len()),"variance_explained":score.variance_explained,"leading_multiplicity":score.leading_multiplicity,"orientation":score.orientation}));
        Ok(())
    }

    fn manifest(
        &self,
        outputs: &[PathBuf],
        graph_statistics: graph::GraphStatistics,
        diagnostics: Vec<serde_json::Value>,
    ) -> Result<StageManifest> {
        let (params, check) = (self.params, self.check);
        let mut manifest = StageManifest {
            schema_version:1,stage:"module_gsea".into(),id:self.project_id.into(),started_at:self.started_at.clone(),finished_at:now_rfc3339(),
            parameters:json!({"algorithm_version":MODULE_ALGORITHM_VERSION,"method":"spearman","neighbor_k":params.neighbors,
                "score_policy":"standardized_full_component_pca_v1","score_variance":"unit_sample_variance",
                "tied_eigenspace_policy":"first_nonzero_canonical_sample_projection_v1",
                "rank_policy":"omit_undefined_and_cap_abs_r_at_1_minus_1e_7_v1",
                "over_representation":"hypergeometric_upper_tail_bh_over_all_module_pathway_tests_v1",
                "preranked_global_adjustment":"bh_over_all_module_pathway_tests_v1",
                "t_degrees_of_freedom":params.degrees_of_freedom.unwrap_or(self.data.col_ids.len().saturating_sub(2)),
                "connectivity_rank_policy":"round_to_1e_minus_10_then_input_gene_order_v1",
                "top_genes_per_module":params.top_genes,"min_module_size":params.min_module_size,
                "permutations":params.permutations,"seed":params.seed,"threads":self.threads.max(1),"limits":self.limits,
                "admission":self.admission,"graph_statistics":graph_statistics,"modules":diagnostics}),
            tool_versions:BTreeMap::from([("mincorr".into(),crate::engines::MINCORR_REVISION.into()),("rsfgsea".into(),crate::engines::RSFGSEA.into())]),
            input_artifacts:self.inputs.clone(), output_artifacts:outputs.iter().map(|path| ManifestArtifact::snapshot_checked("MODULE_GSEA_OUTPUT",path,&check)).collect::<Result<_>>()?,
            notes:vec!["Full modules are connected components of mutual positive Spearman top-20 neighbours. Reporting limits do not affect membership or PCA scores.".into()],
        };
        // Recorded only for the opt-in method, so default manifests are unchanged.
        if let Some(resolution) = params.community_resolution {
            manifest.parameters["module_detection"] = json!({
                "method": "snn_jaccard_louvain_v1",
                "resolution": resolution.0,
                "neighbor_lists": "positive_spearman_top_k_union",
                "node_order": "input_gene_order_strict_improvement_lowest_label_ties"
            });
        }
        Ok(manifest)
    }
}

/// Per-module results gathered for the global tables and the manifest.
#[derive(Default)]
struct Found {
    hits: Vec<super::ora::Hit>,
    sizes: Vec<usize>,
    diagnostics: Vec<serde_json::Value>,
}
