//! Conservative payload estimates checked before loading the numerical matrix.
use anyhow::{Result, bail};
use rnaa_core::model::{CorrelationMethod, OutputMode};
use serde::Serialize;
use std::path::Path;
mod bounded;
mod shape;
pub(crate) use bounded::BoundedMatrixReader;
pub(crate) use shape::ShapeInspector;
#[cfg(test)]
pub(super) use shape::inspect_shape_reader;
pub(super) use shape::{Shape, inspect_table_shape_reader};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct CorrelationLimits {
    pub block_rows: usize,
    pub max_memory_mb: usize,
    pub max_output_mb: usize,
}
impl Default for CorrelationLimits {
    fn default() -> Self {
        Self::from(&rnaa_core::config::CorrConfig::default())
    }
}
impl From<&rnaa_core::config::CorrConfig> for CorrelationLimits {
    fn from(config: &rnaa_core::config::CorrConfig) -> Self {
        Self {
            block_rows: config.block_rows,
            max_memory_mb: config.max_memory_mb,
            max_output_mb: config.max_output_mb,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct CorrelationEstimate {
    pub genes: usize,
    pub samples: usize,
    pub input_bytes: u64,
    pub working_bytes: u128,
    pub output_bytes: u128,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct AdjustmentEstimate {
    pub genes: usize,
    pub samples: usize,
    pub input_bytes: u64,
    pub gene_id_bytes: u64,
    pub memory_bytes: u64,
    pub output_bytes: u64,
}

/// Legacy convenience estimate, including model preparation memory but only the
/// adjusted matrix's disk bytes. Shared admission uses AdjustmentPlan instead.
pub fn estimate_adjustment(
    path: &Path,
    sheet: &Path,
    residualize: bool,
) -> Result<AdjustmentEstimate> {
    let source = rnaa_core::ManifestArtifact::snapshot_checked("MATRIX", path, &|| Ok(()))?;
    let shape = super::matrix_input::inspect(&source, &|| Ok(()))?;
    if shape.genes == 0 || shape.samples < 2 {
        bail!("adjustment requires nonempty genes and at least two samples");
    }
    let n = shape.genes as u128;
    let s = shape.samples as u128;
    let add = |a: u128, b: u128| {
        a.checked_add(b)
            .ok_or_else(|| anyhow::anyhow!("adjustment estimate overflow"))
    };
    let mul = |a: u128, b: u128| {
        a.checked_mul(b)
            .ok_or_else(|| anyhow::anyhow!("adjustment estimate overflow"))
    };
    let input_bytes = std::fs::metadata(path)?.len();
    let mut memory = 64_u128 * 1024 * 1024;
    for term in [
        mul(shape.id_bytes, 8)?,
        mul(n, 512)?,
        mul(shape.max_record_bytes, 4)?,
        mul(shape.header_bytes, 4)?,
        mul(s, 1024)?,
        mul(u128::from(input_bytes), 4)?,
    ] {
        memory = add(memory, term)?;
    }
    if residualize {
        let metadata_bytes = std::fs::metadata(sheet)?.len() as u128;
        let metadata = inspect_table_shape_reader(std::fs::File::open(sheet)?, &|| Ok(()))?;
        let header_bytes = metadata.header_bytes;
        let header_fields = metadata.samples as u128 + 1;
        let rows = metadata.genes as u128;
        for term in [
            mul(metadata_bytes, 32)?,
            mul(rows, add(mul(header_bytes, 2)?, mul(header_fields, 128)?)?)?,
            mul(s, mul(s, 256)?)?,
        ] {
            memory = add(memory, term)?;
        }
    }
    let binary = super::matrix_input::expression_plan(shape)?;
    memory = add(memory, (binary.working_bytes()? - 64 * 1024 * 1024) as u128)?;
    let output = binary.output_bytes as u128;
    Ok(AdjustmentEstimate {
        genes: shape.genes,
        samples: shape.samples,
        input_bytes,
        gene_id_bytes: u64::try_from(shape.id_bytes).map_err(|_| {
            anyhow::anyhow!("adjustment gene identifiers exceed resource accounting")
        })?,
        memory_bytes: u64::try_from(memory).map_err(|_| {
            anyhow::anyhow!("adjustment memory estimate exceeds resource accounting")
        })?,
        output_bytes: u64::try_from(output).map_err(|_| {
            anyhow::anyhow!("adjustment output estimate exceeds resource accounting")
        })?,
    })
}
impl CorrelationLimits {
    pub fn preflight(
        &self,
        path: &Path,
        method: CorrelationMethod,
        mode: &OutputMode,
        threads: usize,
    ) -> Result<CorrelationEstimate> {
        let source = rnaa_core::ManifestArtifact::snapshot_checked("MATRIX", path, &|| Ok(()))?;
        self.preflight_source_checked(&source, method, mode, threads, &|| Ok(()))
    }
    pub fn preflight_source_checked(
        &self,
        source: &rnaa_core::ManifestArtifact,
        method: CorrelationMethod,
        mode: &OutputMode,
        threads: usize,
        check: &impl Fn() -> Result<()>,
    ) -> Result<CorrelationEstimate> {
        let shape = super::matrix_input::inspect(source, check)?;
        self.estimate_shape(shape, source.bytes, method, mode, threads)
    }
    pub(super) fn estimate_shape(
        &self,
        shape: Shape,
        input_bytes: u64,
        method: CorrelationMethod,
        mode: &OutputMode,
        threads: usize,
    ) -> Result<CorrelationEstimate> {
        if shape.genes < 2 || shape.samples < 2 {
            bail!("correlation requires at least two genes and two samples");
        }
        if self.block_rows == 0
            || self.block_rows > 1024
            || self.max_memory_mb == 0
            || self.max_output_mb == 0
        {
            bail!("correlation requires block_rows in 1..=1024 and positive memory/output limits");
        }
        match mode {
            OutputMode::TopK { k: 0 } => bail!("top-k correlation requires k greater than zero"),
            OutputMode::Threshold { min_abs_r }
                if !min_abs_r.is_finite() || !(0.0..=1.0).contains(min_abs_r) =>
            {
                bail!("correlation threshold must be finite and within [0, 1]")
            }
            _ => {}
        }
        let Shape {
            genes,
            samples,
            max_id,
            id_bytes,
            header_bytes,
            max_record_bytes,
        } = shape;
        let n = genes as u128;
        let s = samples as u128;
        let block = self.block_rows.min(genes) as u128;
        let k = match mode {
            OutputMode::TopK { k } => (*k).min(genes - 1) as u128,
            _ => 0,
        };
        let width = super::stream::column_width(self.block_rows, genes) as u128;
        // Include input/flatten overlap, IDs, containers, tile, row preparation and
        // growable stripe/heap capacities. HellCor has (20+1)^2 scratch per sample.
        let engine_scratch = if method == CorrelationMethod::Hellcor {
            ((block + width) * 32 * s + threads.max(1) as u128 * (448 * s + 1024)) * 8
        } else {
            ((block + width) * s + threads.max(1) as u128 * s * 32) * 8
        };
        // Top-k keeps a heap for every gene (pairs are offered to both rows);
        // other modes keep one stripe of rows.
        let stripe = if matches!(mode, OutputMode::TopK { .. }) {
            n * k * 32
        } else {
            block * n * 32
        };

        let mut working_bytes = n * s * 32
            + n * 256
            + id_bytes * 3
            + header_bytes * 3
            + max_record_bytes * 4
            + block * width * 16
            + engine_scratch
            + stripe
            + s * 128
            + (input_bytes / 64) as u128;
        let edges = match mode {
            OutputMode::Dense => n * n,
            OutputMode::TopK { .. } => n * k,
            OutputMode::Threshold { .. } => n * (n - 1) / 2,
        };
        // f64 Display may emit a subnormal using over 320 decimal places. IDs may
        // need TSV quoting. Use a conservative upper bound, not an average value.
        let output_bytes = if matches!(mode, OutputMode::Dense) {
            let labels = id_bytes * 2 + (n + 1) * 16;
            let plan = rnaa_formats::matrix_h5::MatrixPlan::new(
                genes as u64,
                genes as u64,
                rnaa_formats::matrix_h5::MatrixKind::DenseCorrelation,
                false,
                labels
                    .try_into()
                    .map_err(|_| anyhow::anyhow!("dense matrix labels exceed byte accounting"))?,
            )?;
            working_bytes += plan.working_bytes()? as u128;
            plan.output_bytes as u128
        } else {
            let statistics = if super::edge_stats::applies(method, mode) {
                working_bytes += super::edge_stats::WORKING_BYTES;
                edges * super::edge_stats::EXTRA_BYTES_PER_EDGE
            } else {
                0
            };
            edges * (330 + max_id as u128 * 4 + 8) + statistics + id_bytes * 2 + n * 8 + 1024
        };
        if working_bytes > self.max_memory_mb as u128 * 1048576 {
            bail!(
                "correlation working estimate {working_bytes} bytes exceeds max_memory_mb={}; reduce block_rows/threads/genes or raise the limit",
                self.max_memory_mb
            );
        }
        if output_bytes > self.max_output_mb as u128 * 1048576 {
            bail!(
                "correlation output estimate {output_bytes} bytes exceeds max_output_mb={}; select fewer edges/genes or raise the limit",
                self.max_output_mb
            );
        }
        Ok(CorrelationEstimate {
            genes,
            samples,
            input_bytes,
            working_bytes,
            output_bytes,
        })
    }
}
