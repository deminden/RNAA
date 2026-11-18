//! Module workflows keep graph membership, PCA scores and reporting independent.
mod admission;
mod communities;
mod graph;
mod ora;
mod output;
mod pca;
mod plan;
pub use plan::{
    ModuleGseaPlan, preflight_module_gsea_checked, preflight_module_gsea_source_checked,
};
mod ranking;
mod workflow;
pub use pca::{ModuleScore, standardized_module_score};
use std::path::PathBuf;
pub use workflow::{
    run_module_gsea, run_module_gsea_with_limits, run_module_gsea_with_plan_checked,
    validate_module_gsea, validate_module_gsea_plan_checked,
};

pub const MODULE_ALGORITHM_VERSION: u32 = 3;
/// Neighbours per gene used before the count became configurable.
pub const DEFAULT_MODULE_NEIGHBORS: usize = 20;
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModuleGseaParams {
    pub gmt_path: PathBuf,
    pub top_genes: usize,
    pub min_module_size: usize,
    /// Neighbours per gene in the mutual k-nearest-neighbour graph.
    pub neighbors: usize,
    pub permutations: usize,
    pub seed: u64,
    pub pathway_min_size: usize,
    pub pathway_max_size: Option<usize>,
    /// Degrees of freedom of the module-membership t statistic; `None` means
    /// `samples - 2` (no adjustment). Residualised inputs pass the partial
    /// correlation degrees of freedom (see `correlation_degrees_of_freedom`).
    pub degrees_of_freedom: Option<usize>,
    /// `None`: modules are connected components of the mutual neighbour graph
    /// (the default). `Some(resolution)`: Louvain communities of the shared
    /// nearest-neighbour graph at that resolution.
    pub community_resolution: Option<rnaa_core::config::Resolution>,
}

impl From<&rnaa_core::config::CorrModuleConfig> for ModuleGseaParams {
    fn from(config: &rnaa_core::config::CorrModuleConfig) -> Self {
        Self {
            gmt_path: config.gmt_path.clone(),
            top_genes: config.top_genes,
            min_module_size: config.min_module_size,
            neighbors: config.neighbors,
            permutations: config.permutations,
            seed: config.seed,
            pathway_min_size: config.pathway_min_size,
            pathway_max_size: config.pathway_max_size,
            degrees_of_freedom: None,
            community_resolution: config.community_resolution,
        }
    }
}

impl From<&ModuleGseaParams> for rnaa_core::config::CorrModuleConfig {
    fn from(params: &ModuleGseaParams) -> Self {
        Self {
            gmt_path: params.gmt_path.clone(),
            top_genes: params.top_genes,
            min_module_size: params.min_module_size,
            neighbors: params.neighbors,
            permutations: params.permutations,
            seed: params.seed,
            pathway_min_size: params.pathway_min_size,
            pathway_max_size: params.pathway_max_size,
            community_resolution: params.community_resolution,
        }
    }
}
