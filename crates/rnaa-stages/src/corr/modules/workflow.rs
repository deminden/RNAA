//! Strict module admission, bounded graph/PCA work and owned local thread budget.
use super::super::{Prepared, ProducedTables, limits::CorrelationLimits};
use super::{MODULE_ALGORITHM_VERSION, admission, graph, output::Tables, plan::ModuleGseaPlan};
use anyhow::{Context, Result, bail};
use rnaa_analysis::modules::{self, EnrichmentOptions, Pathway};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectPaths, StageManifest,
    config::CorrModuleConfig,
    generations::Generation,
    model::{ArtifactKind, CorrelationMethod, StageOutput},
    util::{HashingWriter, OutputBudget, now_rfc3339},
};
use serde::Serialize;
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::{Path, PathBuf},
};

/// Capture table digests at their final paths within an owned generation.
pub fn run_module_gsea(
    paths: &ProjectPaths,
    project_id: &str,
    plan: &ModuleGseaPlan,
    generation: Option<&Generation>,
    fence: &Fence<'_>,
) -> Result<ProducedTables> {
    let started_at = now_rfc3339();
    let measurement = rnaa_runtime::metrics::Measurement::start();
    let (data, pathways, admission) = admission::load(plan, fence)?;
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
        measurement,
        paths,
        project_id,
        generation,
        params: &plan.params,
        degrees_of_freedom: plan.degrees_of_freedom,
        limits: plan.limits,
        threads: plan.threads,
        fence,
    };
    pool.install(|| execute.run(&pool))
}

struct Execution<'a> {
    data: super::super::matrix_input::Matrix,
    pathways: Vec<Pathway>,
    admission: admission::Admission,
    inputs: Vec<ManifestArtifact>,
    started_at: String,
    measurement: rnaa_runtime::metrics::Measurement,
    paths: &'a ProjectPaths,
    project_id: &'a str,
    generation: Option<&'a Generation>,
    params: &'a CorrModuleConfig,
    degrees_of_freedom: usize,
    limits: CorrelationLimits,
    threads: usize,
    fence: &'a Fence<'a>,
}
impl Execution<'_> {
    fn run(self, pool: &rayon::ThreadPool) -> Result<ProducedTables> {
        let fence = self.fence;
        fence.poll()?;
        let prepared = Prepared::new(self.data.rows(), CorrelationMethod::Spearman, fence)?;
        let (modules, graph_statistics) = graph::detect(
            &prepared,
            self.params.min_module_size,
            self.params.neighbors,
            self.params
                .community_resolution
                .map(|resolution| resolution.0),
            self.limits.block_rows,
            pool,
            fence,
        )?;
        if graph_statistics.largest_component * 2 > self.data.genes.len() {
            tracing::warn!(
                largest = graph_statistics.largest_component,
                genes = self.data.genes.len(),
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
        let staged = tempfile::Builder::new()
            .prefix(".rnaa-modules-")
            .tempdir_in(&directory)?;
        let budget = OutputBudget::new(self.admission.output_bytes.try_into()?, "module");
        let mut tables = Tables::open(staged.path(), &self.data.samples, &budget, fence)?;
        let over_representation =
            super::ora::Index::new(&self.pathways, self.admission.eligible_genes, fence)?;
        let mut found = Found::default();
        for (index, module) in modules.iter().enumerate() {
            fence.poll()?;
            self.module(
                &prepared,
                &over_representation,
                index,
                module,
                &mut tables,
                &mut found,
            )?;
        }
        let names = self
            .pathways
            .iter()
            .map(|pathway| pathway.name.as_str())
            .collect::<Vec<_>>();
        let outputs = tables.finish(
            &found.hits,
            found.sizes.len() * self.pathways.len(),
            &names,
            &found.sizes,
            &over_representation,
        )?;
        self.publish(
            outputs,
            staged.path(),
            &directory,
            &budget,
            graph_statistics,
            found.diagnostics,
        )
    }

    fn publish(
        &self,
        mut outputs: Vec<StageOutput>,
        staged: &Path,
        directory: &Path,
        budget: &OutputBudget,
        graph_statistics: graph::GraphStatistics,
        diagnostics: Vec<ModuleDiagnostic>,
    ) -> Result<ProducedTables> {
        let fence = self.fence;
        for (_, path) in &outputs {
            fence.poll()?;
            fs::OpenOptions::new().write(true).open(path)?.sync_all()?;
        }
        let pending = if let Some(generation) = self.generation {
            // This payload stays private until the outer generation commits.
            directory.strip_prefix(&generation.head().payload_path)?;
            install_outputs(&mut outputs, directory, fence)?;
            generation
                .protect_payload_files(outputs.iter().map(|(_, path)| path.as_path()), fence)?;
            outputs.len()
        } else {
            0
        };
        let manifest_path = staged.join("module_fgsea_manifest.json");
        let manifest = self.manifest(&outputs, directory, graph_statistics, diagnostics)?;
        let mut file = fs::File::create(&manifest_path)?;
        let encoded = {
            let mut output = HashingWriter::new(budget.writer_fenced(&mut file, fence));
            serde_json::to_writer_pretty(&mut output, &manifest)?;
            output.flush()?;
            output.finish().1
        };
        file.sync_all()?;
        drop(file);
        let receipt_path = output_path(directory, &manifest_path)?;
        outputs.push((ArtifactKind::Manifest, manifest_path));
        for input in &self.inputs {
            input.require_current(fence, "module input changed during computation")?;
        }
        install_outputs(&mut outputs[pending..], directory, fence)?;
        #[cfg(unix)]
        fs::File::open(directory)?.sync_all()?;
        let mut witnesses = manifest.output_artifacts;
        witnesses.push(ManifestArtifact::from_digest(
            "MANIFEST",
            &receipt_path,
            encoded,
        ));
        Ok(ProducedTables { outputs, witnesses })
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
        let (data, params, fence) = (&self.data, self.params, self.fence);
        let id = format!("M{:04}", index + 1);
        let score = modules::score(|gene| data.rows().nth(gene), module, fence)
            .with_context(|| format!("PCA failed for module {id}"))?;
        tables.module(&id, module, &data.genes, &score, params.top_genes)?;
        let results = modules::rank_and_enrich(
            prepared,
            &score,
            &data.genes,
            &self.pathways,
            EnrichmentOptions {
                degrees_of_freedom: self.degrees_of_freedom,
                eligible_genes: self.admission.eligible_genes,
                permutations: params.permutations,
                multilevel: !params.simple_permutations,
                seed: params.seed,
                min_pathway_size: self.admission.pathway_min_size,
                max_pathway_size: self.admission.pathway_max_size,
            },
            fence,
            |gene, r, t| tables.rank(&id, gene, r, t),
        )?;
        if results.len() != self.pathways.len() {
            bail!("enrichment omitted an admitted pathway for module {id}");
        }
        tables.enrichment(&id, module.members.len(), &results)?;
        found.hits.extend(over_representation.module(
            index as u32,
            module.members.iter().map(|&gene| data.genes[gene].as_str()),
            module.members.len(),
            fence,
        )?);
        found.sizes.push(module.members.len());
        found.diagnostics.push(ModuleDiagnostic {
            module_id: id,
            module_size: module.members.len(),
            reported_genes: params.top_genes.min(module.members.len()),
            variance_explained: score.variance_explained,
            leading_multiplicity: score.leading_multiplicity,
            orientation: score.orientation,
        });
        Ok(())
    }

    fn manifest(
        &self,
        outputs: &[StageOutput],
        directory: &Path,
        graph_statistics: graph::GraphStatistics,
        diagnostics: Vec<ModuleDiagnostic>,
    ) -> Result<StageManifest> {
        let params = self.params;
        let output_artifacts = outputs
            .iter()
            .map(|(_, path)| {
                let mut witness =
                    ManifestArtifact::snapshot_checked("MODULE_GSEA_OUTPUT", path, self.fence)?;
                witness.path = output_path(directory, path)?.display().to_string();
                Ok(witness)
            })
            .collect::<Result<_>>()?;
        let envelope =
            StageManifest::completed("module_gsea", self.project_id, self.started_at.clone());
        let mut manifest = StageManifest {
            parameters: serde_json::to_value(ModuleParameters {
                algorithm_version: MODULE_ALGORITHM_VERSION,
                method: "spearman",
                neighbor_k: params.neighbors,
                score_policy: "standardized_smaller_gram_pca_v2",
                score_variance: "unit_sample_variance",
                tied_eigenspace_policy: "first_nonzero_canonical_sample_projection_v1",
                rank_policy: "omit_undefined_and_cap_abs_r_at_1_minus_1e_7_v1",
                over_representation: "hypergeometric_upper_tail_bh_over_all_module_pathway_tests_v1",
                preranked_global_adjustment: "bh_over_all_module_pathway_tests_v1",
                t_degrees_of_freedom: self.degrees_of_freedom,
                connectivity_rank_policy: "round_to_1e_minus_10_then_input_gene_order_v1",
                top_genes_per_module: params.top_genes,
                min_module_size: params.min_module_size,
                preranked_test: if params.simple_permutations {
                    "fgsea_simple"
                } else {
                    "fgsea_multilevel"
                },
                permutations: params.permutations,
                seed: params.seed,
                threads: self.threads.max(1),
                limits: self.limits,
                admission: &self.admission,
                graph_statistics,
                modules: diagnostics,
                module_detection: params.community_resolution.map(|resolution| ModuleDetection {
                    method: "snn_jaccard_louvain_v1",
                    resolution: resolution.0,
                    neighbor_lists: "positive_spearman_top_k_union",
                    node_order: "input_gene_order_strict_improvement_lowest_label_ties",
                }),
            })?,
            tool_versions: BTreeMap::from([
                ("mincorr".into(), crate::engines::MINCORR_REVISION.into()),
                ("rsfgsea".into(), crate::engines::RSFGSEA.into()),
            ]),
            input_artifacts: self.inputs.clone(),
            output_artifacts,
            notes: vec!["Full modules are connected components of mutual positive Spearman top-20 neighbours. Reporting limits do not affect membership or PCA scores.".into()],
            ..envelope
        };
        manifest.set_execution_metrics(&self.measurement)?;
        Ok(manifest)
    }
}

fn output_path(directory: &Path, staged: &Path) -> Result<PathBuf> {
    Ok(directory.join(
        staged
            .file_name()
            .context("staged module output has no filename")?,
    ))
}

fn install_outputs(outputs: &mut [StageOutput], directory: &Path, fence: &Fence<'_>) -> Result<()> {
    for (_, path) in outputs {
        let destination = output_path(directory, path)?;
        fence.check_now()?;
        fs::rename(&*path, &destination)?;
        *path = destination;
    }
    Ok(())
}

/// Per-module results gathered for the global tables and the manifest.
#[derive(Default)]
struct Found {
    hits: Vec<super::ora::Hit>,
    sizes: Vec<usize>,
    diagnostics: Vec<ModuleDiagnostic>,
}

#[derive(Serialize)]
struct ModuleDiagnostic {
    module_id: String,
    module_size: usize,
    reported_genes: usize,
    variance_explained: f64,
    leading_multiplicity: usize,
    orientation: &'static str,
}

#[derive(Serialize)]
struct ModuleParameters<'a> {
    algorithm_version: u32,
    method: &'static str,
    neighbor_k: usize,
    score_policy: &'static str,
    score_variance: &'static str,
    tied_eigenspace_policy: &'static str,
    rank_policy: &'static str,
    over_representation: &'static str,
    preranked_global_adjustment: &'static str,
    t_degrees_of_freedom: usize,
    connectivity_rank_policy: &'static str,
    top_genes_per_module: usize,
    min_module_size: usize,
    preranked_test: &'static str,
    permutations: usize,
    seed: u64,
    threads: usize,
    limits: CorrelationLimits,
    admission: &'a admission::Admission,
    graph_statistics: graph::GraphStatistics,
    modules: Vec<ModuleDiagnostic>,
    #[serde(skip_serializing_if = "Option::is_none")]
    module_detection: Option<ModuleDetection>,
}

#[derive(Serialize)]
struct ModuleDetection {
    method: &'static str,
    resolution: f64,
    neighbor_lists: &'static str,
    node_order: &'static str,
}
