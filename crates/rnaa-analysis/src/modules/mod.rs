//! In-memory co-expression modules, eigengenes and pathway tests.
mod communities;
pub mod graph;
pub mod ora;
mod ranking;

use crate::{
    correlation::Prepared,
    module_pca::{ModuleScore, standardized_module_score},
};
use anyhow::{Context, Result, bail};
use ranking::t_score;
use rnaa_runtime::{Fence, error::Condition};
pub use rsfgsea::prelude::{EnrichmentResult, Pathway};
use rsfgsea::{
    FgseaOptions,
    prelude::{RankedList, run_fgsea},
};

/// Score a module using its rows in the original matrix order.
pub fn score<'a>(
    mut row: impl FnMut(usize) -> Option<&'a [f64]>,
    module: &graph::Module,
    fence: &Fence<'_>,
) -> Result<ModuleScore> {
    let members = module
        .members
        .iter()
        .map(|&gene| {
            fence.check()?;
            row(gene).context("module member is outside the expression matrix")
        })
        .collect::<Result<Vec<_>>>()?;
    standardized_module_score(&members, fence)
}

/// Analysis settings for the nonconstant gene and filtered pathway universe.
pub struct EnrichmentOptions {
    pub degrees_of_freedom: usize,
    pub eligible_genes: usize,
    pub permutations: usize,
    /// Refine small p-values with fgsea's multilevel method.
    pub multilevel: bool,
    pub seed: u64,
    pub min_pathway_size: usize,
    pub max_pathway_size: usize,
}

/// The fgsea tail counts add a pseudocount before conversion to floating point.
pub fn check_permutation_count(permutations: usize) -> Result<()> {
    if permutations == usize::MAX {
        return Err(Condition::ResourceRefused
            .with_message("fgsea permutations leave no room for the tail pseudocount"));
    }
    Ok(())
}

/// Correlate genes with the module score and pass each defined rank to
/// `write_rank` in input order. Only retain the ranks needed by fgsea.
pub fn rank_and_enrich(
    prepared: &Prepared,
    score: &ModuleScore,
    row_ids: &[String],
    pathways: &[Pathway],
    options: EnrichmentOptions,
    fence: &Fence<'_>,
    mut write_rank: impl FnMut(&str, f64, f64) -> Result<()>,
) -> Result<Vec<EnrichmentResult>> {
    check_permutation_count(options.permutations)?;
    let correlations = prepared.correlations_with(&score.values, fence)?;
    if row_ids.len() != correlations.len() {
        bail!("gene IDs do not match the prepared module matrix");
    }
    let mut genes = Vec::new();
    let mut scores = Vec::new();
    for (gene, &r) in row_ids.iter().zip(&correlations) {
        fence.check()?;
        if !r.is_finite() {
            continue;
        }
        let t = t_score(r, options.degrees_of_freedom);
        write_rank(gene, r, t)?;
        genes.push(gene.clone());
        scores.push(t);
    }
    if genes.len() != options.eligible_genes {
        bail!("module score produced an undefined correlation for a nonconstant gene");
    }
    fence.poll()?;
    let results = enrich(genes, scores, pathways, &options);
    fence.poll()?;
    Ok(results)
}

/// Run fgsea on a ranking. Every score must be finite.
pub fn enrich(
    genes: Vec<String>,
    scores: Vec<f64>,
    pathways: &[Pathway],
    options: &EnrichmentOptions,
) -> Vec<EnrichmentResult> {
    run_fgsea(
        &RankedList::new(genes, scores),
        pathways,
        &FgseaOptions {
            n_perm: options.permutations,
            multilevel: options.multilevel,
            seed: Some(options.seed),
            min_size: options.min_pathway_size,
            max_size: options.max_pathway_size,
            ..FgseaOptions::default()
        },
    )
}

#[cfg(test)]
mod tests;
