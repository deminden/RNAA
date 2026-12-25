//! Fixed-buffer input planning; decoded matrices/pathways belong to admitted work.
use super::super::limits::{CorrelationLimits, Shape};
use anyhow::{Context, Result, anyhow};
use rnaa_storage::error::{Condition, tag};
use rnaa_storage::{Fence, ManifestArtifact, config::CorrModuleConfig};
use std::path::Path;
mod pathways;
pub(super) use pathways::BoundedPathways;
use pathways::{PathwayShape, pathway_shape};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModuleGseaPlan {
    pub(super) shape: Shape,
    pub(super) pathways: PathwayShape,
    pub(super) inputs: [ManifestArtifact; 2],
    pub(super) params: CorrModuleConfig,
    pub(super) degrees_of_freedom: usize,
    pub(super) limits: CorrelationLimits,
    pub(super) threads: usize,
    memory_bytes: u64,
    output_bytes: u64,
}
impl ModuleGseaPlan {
    pub fn matrix_input(&self) -> &ManifestArtifact {
        &self.inputs[0]
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    pub fn threads(&self) -> usize {
        self.threads
    }
}

/// Residualized inputs supply partial-correlation degrees of freedom.
/// With unadjusted inputs, pass `None` to use the sample count minus two.
pub fn preflight_module_gsea(
    matrix: &ManifestArtifact,
    pathways: &ManifestArtifact,
    params: &CorrModuleConfig,
    limits: CorrelationLimits,
    threads: usize,
    degrees_of_freedom: Option<usize>,
    fence: &Fence<'_>,
) -> Result<ModuleGseaPlan> {
    params
        .validate()
        .map_err(|error| tag(error, Condition::InvalidConfiguration))?;
    rnaa_analysis::modules::check_permutation_count(params.permutations)?;
    limits.validate()?;
    if Path::new(&pathways.path) != params.gmt_path || pathways.kind != "PATHWAYS" {
        return Err(
            Condition::InputChanged.with_message("module pathways differ from the captured input")
        );
    }
    let shape = super::super::matrix_input::inspect(matrix, fence)?;
    if shape.samples < 3 {
        return Err(Condition::InvalidInput
            .with_message("module enrichment requires at least three samples"));
    }
    if params.min_module_size > shape.genes {
        return Err(Condition::InvalidInput
            .with_message("module-min-size exceeds the number of input genes"));
    }
    let mut gmt = pathways.reader_checked(fence)?;
    let stats = pathway_shape(&mut gmt, fence)?;
    gmt.finish()?;
    if stats.pathways == 0 {
        return Err(Condition::InvalidInput.with_message("module GMT has no pathways"));
    }
    let n = shape.genes as u128;
    let s = shape.samples as u128;
    let modules = n / params.min_module_size as u128;
    let b = limits.block_rows.min(shape.genes) as u128;
    let width =
        rnaa_analysis::correlation::top_k::column_width(limits.block_rows, shape.genes) as u128;
    let eigen_side = n.min(s);
    let memory = sum(&[
        product(&[n, s, 64])?,
        // PCA solves the smaller Gram problem, even for a module containing
        // the entire gene universe. Lifting the axes uses the row-sized term.
        product(&[eigen_side, eigen_side, 128])?,
        product(&[n, 2048])?,
        product(&[n, params.neighbors as u128, 32])?,
        // SNN graph, its sort and one aggregated copy, when communities are used.
        if params.community_resolution.is_some() {
            product(&[n, params.neighbors as u128, 160])?
        } else {
            0
        },
        product(&[b, width, 16])?,
        product(&[shape.id_bytes, 8])?,
        product(&[shape.header_bytes, 3])?,
        product(&[shape.max_record_bytes, 4])?,
        product(&[pathways.bytes as u128, 12])?,
        product(&[stats.tabs, 192])?,
        product(&[stats.pathways, 256])?,
        product(&[n, threads.max(1) as u128, 256])?,
        fgsea_parallel_bytes(n, stats, params, threads)?,
        fgsea_multilevel_bytes(n, stats, params, threads)?,
        // Over-representation: gene index and hits (each GMT entry at most
        // once), and one preranked p-value per module and pathway.
        product(&[stats.tabs, 96])?,
        product(&[modules, stats.pathways, 8])?,
        64 * 1024 * 1024,
        (matrix.bytes / 64) as u128,
    ])?;
    if memory > limits.max_memory_mb as u128 * 1048576 {
        return Err(tag(
            anyhow!(
                "module working estimate {memory} bytes exceeds max_memory_mb={}",
                limits.max_memory_mb
            ),
            Condition::ResourceRefused,
        ));
    }
    let pathway_row = sum(&[product(&[stats.max_name, 2])?, 2048])?;
    let per_module = sum(&[
        product(&[n, sum(&[product(&[shape.max_id as u128, 2])?, 768])?])?,
        product(&[s, 384])?,
        product(&[stats.pathways, pathway_row])?,
    ])?;
    // The preranked table is staged once before its global adjustment is
    // appended, and each over-representation row comes from one GMT entry.
    let output = sum(&[
        product(&[modules, per_module])?,
        product(&[modules, stats.pathways, pathway_row])?,
        product(&[stats.tabs, pathway_row])?,
        product(&[n, sum(&[product(&[shape.max_id as u128, 4])?, 768])?])?,
        64 * 1024,
    ])?;
    if output > limits.max_output_mb as u128 * 1048576 {
        return Err(tag(
            anyhow!(
                "module output estimate {output} bytes exceeds max_output_mb={}",
                limits.max_output_mb
            ),
            Condition::ResourceRefused,
        ));
    }
    Ok(ModuleGseaPlan {
        shape,
        pathways: stats,
        inputs: [matrix.clone(), pathways.clone()],
        params: params.clone(),
        degrees_of_freedom: degrees_of_freedom.unwrap_or(shape.samples - 2),
        limits,
        threads: threads.max(1),
        memory_bytes: memory
            .try_into()
            .context("module working estimate exceeds resource accounting")?,
        output_bytes: output
            .try_into()
            .context("module output estimate exceeds resource accounting")?,
    })
}

fn fgsea_parallel_bytes(
    genes: u128,
    pathways: PathwayShape,
    params: &CorrModuleConfig,
    threads: usize,
) -> Result<u128> {
    // rsfgsea uses serial, in-place counters below this threshold.
    // Per-pathway counters and per-worker scratch are charged above.
    if threads <= 1 || pathways.pathways < 128 {
        return Ok(0);
    }
    let widest = pathways
        .max_members
        .min(genes - 1)
        .min(params.pathway_max_size.map_or(genes, |size| size as u128));
    let permutations = params.permutations as u128;
    let chunk = permutations.min(1000.max(permutations.div_ceil(128)));
    // Simple mode processes one seed chunk at a time. The default parallel
    // path keeps up to 4,096 cumulative f64 score vectors for its widest set.
    let score_block = sum(&[
        product(&[chunk.min(4096), sum(&[product(&[widest, 8])?, 32])?])?,
        4096 * 24,
    ])?;
    // The optional alternative parallel engine reduces six counters per
    // pathway for each work chunk. Cover either engine with one reservation.
    let tally_bytes = product(&[chunk.min(threads as u128 * 8), pathways.pathways, 48])?;
    Ok(score_block.max(tally_bytes))
}

/// Each worker refines the pathways of one size with two chains, one for each
/// direction. A chain keeps 101 sets of that size and the scores of its levels.
fn fgsea_multilevel_bytes(
    genes: u128,
    pathways: PathwayShape,
    params: &CorrModuleConfig,
    threads: usize,
) -> Result<u128> {
    const SETS: u128 = 101;
    if params.simple_permutations {
        return Ok(0);
    }
    let widest = pathways
        .max_members
        .min(genes - 1)
        .min(params.pathway_max_size.map_or(genes, |size| size as u128));
    let chain = sum(&[
        product(&[genes, 32])?,
        product(&[SETS, sum(&[product(&[widest, 32])?, 4096])?])?,
        1024 * 1024,
    ])?;
    product(&[threads.max(1) as u128, 2, chain])
}

fn sum(values: &[u128]) -> Result<u128> {
    values.iter().try_fold(0_u128, |a, b| {
        a.checked_add(*b)
            .context("module working estimate overflow")
    })
}
fn product(values: &[u128]) -> Result<u128> {
    values.iter().try_fold(1_u128, |a, b| {
        a.checked_mul(*b)
            .context("module working estimate overflow")
    })
}
