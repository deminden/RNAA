//! Fixed-buffer input planning; decoded matrices/pathways belong to admitted work.
use super::{
    super::limits::{CorrelationLimits, Shape},
    ModuleGseaParams,
};
use anyhow::{Context, Result, bail};
use rnaa_core::{ManifestArtifact, model::AdjustedMatrix};
mod pathways;
pub(super) use pathways::BoundedPathways;
use pathways::{PathwayShape, pathway_shape};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModuleGseaPlan {
    pub(super) shape: Shape,
    pub(super) pathways: PathwayShape,
    pub(super) inputs: [ManifestArtifact; 2],
    pub(super) params: ModuleGseaParams,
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
    pub(super) fn verify_path(&self, path: &std::path::Path) -> Result<()> {
        if self.inputs[0].path != path.to_string_lossy() {
            bail!("module input differs from its admitted plan");
        }
        Ok(())
    }
}

pub fn preflight_module_gsea_checked(
    matrix: &AdjustedMatrix,
    params: &ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
    check: &impl Fn() -> Result<()>,
) -> Result<ModuleGseaPlan> {
    let source = ManifestArtifact::snapshot_checked("ADJUSTED_MATRIX", &matrix.matrix_path, check)?;
    preflight_module_gsea_source_checked(&source, params, limits, threads, check)
}

pub fn preflight_module_gsea_source_checked(
    matrix: &ManifestArtifact,
    params: &ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
    check: &impl Fn() -> Result<()>,
) -> Result<ModuleGseaPlan> {
    params.validate()?;
    if limits.block_rows == 0
        || limits.block_rows > 1024
        || limits.max_memory_mb == 0
        || limits.max_output_mb == 0
    {
        bail!("invalid module resource limits");
    }
    let inputs = [
        matrix.clone(),
        ManifestArtifact::snapshot_checked("PATHWAYS", &params.gmt_path, check)?,
    ];
    let shape = super::super::matrix_input::inspect(&inputs[0], check)?;
    if shape.samples < 3 {
        bail!("module enrichment requires at least three samples");
    }
    if params.min_module_size > shape.genes {
        bail!("module-min-size exceeds the number of input genes");
    }
    let mut gmt = inputs[1].reader_checked(check)?;
    let stats = pathway_shape(&mut gmt, check)?;
    gmt.finish()?;
    if stats.pathways == 0 {
        bail!("module GMT has no pathways");
    }
    let n = shape.genes as u128;
    let s = shape.samples as u128;
    let b = limits.block_rows.min(shape.genes) as u128;
    let width = super::super::stream::column_width(limits.block_rows, shape.genes) as u128;
    let memory = sum(&[
        product(&[n, s, 64])?,
        product(&[s, s, 128])?,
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
        product(&[inputs[1].bytes as u128, 12])?,
        product(&[stats.tabs, 192])?,
        product(&[stats.pathways, 256])?,
        product(&[n, threads.max(1) as u128, 256])?,
        product(&[params.permutations as u128, stats.pathways, 32])?,
        // Over-representation: gene index and hits (each GMT entry at most
        // once), and one preranked p-value per module and pathway.
        product(&[stats.tabs, 96])?,
        product(&[n / params.min_module_size as u128, stats.pathways, 8])?,
        64 * 1024 * 1024,
        (inputs[0].bytes / 64) as u128,
    ])?;
    if memory > limits.max_memory_mb as u128 * 1048576 {
        bail!(
            "module working estimate {memory} bytes exceeds max_memory_mb={}",
            limits.max_memory_mb
        );
    }
    let per_module = sum(&[
        product(&[n, sum(&[product(&[shape.max_id as u128, 2])?, 768])?])?,
        product(&[s, 384])?,
        product(&[
            stats.pathways,
            sum(&[product(&[stats.max_name, 2])?, 2048])?,
        ])?,
    ])?;
    // The preranked table is staged once before its global adjustment is
    // appended, and each over-representation row comes from one GMT entry.
    let row = sum(&[product(&[stats.max_name, 2])?, 2048])?;
    let output = sum(&[
        product(&[n / params.min_module_size as u128, per_module])?,
        product(&[n / params.min_module_size as u128, stats.pathways, row])?,
        product(&[stats.tabs, row])?,
        product(&[n, sum(&[product(&[shape.max_id as u128, 4])?, 768])?])?,
        64 * 1024,
    ])?;
    if output > limits.max_output_mb as u128 * 1048576 {
        bail!(
            "module output estimate {output} bytes exceeds max_output_mb={}",
            limits.max_output_mb
        );
    }
    Ok(ModuleGseaPlan {
        shape,
        pathways: stats,
        inputs,
        params: params.clone(),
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
