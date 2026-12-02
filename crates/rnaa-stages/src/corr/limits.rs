//! Conservative payload estimates checked before loading the numerical matrix.
use anyhow::{Context, Result, anyhow};
use rnaa_storage::error::{Condition, tag};
use rnaa_storage::model::{CorrelationMethod, OutputMode};
use serde::Serialize;
mod bounded;
mod shape;
pub(crate) use bounded::{BoundedMatrixReader, SelectedRecord};
pub(crate) use shape::ShapeInspector;
pub(crate) use shape::{Shape, capture_table_shape, inspect_table_shape_reader};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct CorrelationLimits {
    pub block_rows: usize,
    pub max_memory_mb: usize,
    pub max_output_mb: usize,
}
impl Default for CorrelationLimits {
    fn default() -> Self {
        Self::from(&rnaa_storage::config::CorrConfig::default())
    }
}
impl From<&rnaa_storage::config::CorrConfig> for CorrelationLimits {
    fn from(config: &rnaa_storage::config::CorrConfig) -> Self {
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
    #[serde(skip_serializing_if = "Option::is_none")]
    pub edge_tsv_bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub edge_scratch_bytes: Option<u64>,
    pub pair_scratch_bytes: u128,
}

impl CorrelationEstimate {
    /// Full output and temporary-file reservation for the network phase.
    pub fn disk_bytes(&self) -> Result<u64> {
        u64::try_from(
            self.output_bytes
                .saturating_add(u128::from(self.edge_scratch_bytes.unwrap_or_default()))
                .saturating_add(self.pair_scratch_bytes),
        )
        .context("correlation disk estimate exceeds resource accounting")
    }
}

impl CorrelationLimits {
    pub(super) fn estimate_shape(
        &self,
        shape: Shape,
        input_bytes: u64,
        method: CorrelationMethod,
        mode: &OutputMode,
        threads: usize,
    ) -> Result<CorrelationEstimate> {
        self.validate_request(shape, mode)?;
        let mut estimate = CorrelationEstimate {
            genes: shape.genes,
            samples: shape.samples,
            input_bytes,
            working_bytes: self.working_bytes(shape, input_bytes, method, mode, threads),
            output_bytes: 0,
            edge_tsv_bytes: None,
            edge_scratch_bytes: None,
            pair_scratch_bytes: 0,
        };
        self.check_memory(estimate.working_bytes)?;
        estimate_output(&mut estimate, shape, method, mode)?;
        self.check_memory(estimate.working_bytes)?;
        let output_bytes = estimate.output_bytes;
        if output_bytes > self.max_output_mb as u128 * 1048576 {
            return Err(tag(
                anyhow!(
                    "correlation output estimate {output_bytes} bytes exceeds max_output_mb={}; select fewer edges/genes or raise the limit",
                    self.max_output_mb
                ),
                Condition::ResourceRefused,
            ));
        }
        Ok(estimate)
    }

    fn validate_request(&self, shape: Shape, mode: &OutputMode) -> Result<()> {
        if shape.genes < 2 || shape.samples < 2 {
            return Err(Condition::InvalidInput
                .with_message("correlation requires at least two genes and two samples"));
        }
        self.validate()?;
        mode.validate()
    }

    pub(super) fn validate(&self) -> Result<()> {
        if self.block_rows == 0
            || self.block_rows > 1024
            || self.max_memory_mb == 0
            || self.max_output_mb == 0
        {
            return Err(Condition::InvalidConfiguration.with_message(
                "correlation requires block_rows in 1..=1024 and positive memory/output limits",
            ));
        }
        Ok(())
    }

    fn working_bytes(
        &self,
        shape: Shape,
        input_bytes: u64,
        method: CorrelationMethod,
        mode: &OutputMode,
        threads: usize,
    ) -> u128 {
        let n = shape.genes as u128;
        let s = shape.samples as u128;
        let block = self.block_rows.min(shape.genes) as u128;
        let width =
            rnaa_analysis::correlation::top_k::column_width(self.block_rows, shape.genes) as u128;
        // HellCor has (20+1)^2 scratch per sample. Saturation lets large
        // dimensions reach the same resource refusal without wrapping.
        let (row_words, per_thread, bytes_per_entry) = match method {
            CorrelationMethod::Hellcor => (32, 448 * s + 1024, 24),
            // Distance correlation retains normalised rows, ranks, sorted
            // indices and distance sums. Overlap retains the output tile.
            CorrelationMethod::Dcor => (8, 32 * s, 24),
            CorrelationMethod::Xi => (2, 32 * s, 24),
            _ => (1, 32 * s, 16),
        };
        let engine_scratch = ((block + width) * row_words * s)
            .saturating_add((threads.max(1) as u128).saturating_mul(per_thread))
            .saturating_mul(8)
            .saturating_add(method.kendall_bitset_bytes(block + width, s));
        // Top-k retains one heap per gene; other modes keep one stripe.
        let stripe = match mode {
            OutputMode::TopK { k } => n.saturating_mul((*k).min(shape.genes - 1) as u128),
            _ => block * n,
        };
        // Include the input, IDs, containers, tiles and retained buffers.
        [
            n.saturating_mul(s).saturating_mul(16),
            n * 256,
            shape.id_bytes.saturating_mul(3),
            shape.header_bytes.saturating_mul(3),
            shape.max_record_bytes.saturating_mul(4),
            block * width * bytes_per_entry,
            engine_scratch,
            stripe.saturating_mul(32),
            s * 128,
            (input_bytes / 64) as u128,
        ]
        .into_iter()
        .fold(0, u128::saturating_add)
    }

    fn check_memory(&self, working_bytes: u128) -> Result<()> {
        if working_bytes > self.max_memory_mb as u128 * 1048576 {
            return Err(tag(
                anyhow!(
                    "correlation working estimate {working_bytes} bytes exceeds max_memory_mb={}; reduce block_rows/threads/genes or raise the limit",
                    self.max_memory_mb
                ),
                Condition::ResourceRefused,
            ));
        }
        Ok(())
    }
}

fn estimate_output(
    estimate: &mut CorrelationEstimate,
    shape: Shape,
    method: CorrelationMethod,
    mode: &OutputMode,
) -> Result<()> {
    let n = shape.genes as u128;
    if matches!(mode, OutputMode::Dense) {
        let labels = shape
            .id_bytes
            .saturating_mul(2)
            .saturating_add((n + 1) * 16);
        let plan = rnaa_formats::matrix_h5::MatrixPlan::new(
            shape.genes as u64,
            shape.genes as u64,
            rnaa_formats::matrix_h5::MatrixKind::DenseCorrelation,
            false,
            labels
                .try_into()
                .context("dense matrix labels exceed byte accounting")?,
        )?;
        estimate.working_bytes = estimate
            .working_bytes
            .saturating_add(plan.working_bytes()? as u128);
        estimate.output_bytes = plan.output_bytes as u128;
        return Ok(());
    }
    let edges = match mode {
        OutputMode::TopK { k } => n * (*k).min(shape.genes - 1) as u128,
        OutputMode::Threshold { .. } => super::edge_stats::pair_limit(shape.genes),
        OutputMode::Dense => unreachable!(),
    };
    // Quoted identifiers and both probability columns can expand on disk.
    let statistics = matches!(
        method,
        CorrelationMethod::Pearson | CorrelationMethod::Spearman | CorrelationMethod::GaussianRank
    );
    let other_columns = shape.max_id as u128 * 4
        + 8
        + u128::from(statistics) * super::edge_stats::EXTRA_BYTES_PER_EDGE;
    let edge_plan = |coefficient_bytes| -> Result<_> {
        let decoded = u64::try_from(
            edges
                .saturating_mul(other_columns + coefficient_bytes)
                .saturating_add(shape.id_bytes.saturating_mul(2))
                .saturating_add(n * 8 + 1024),
        )
        .context("sparse edge estimate exceeds byte accounting")
        .map_err(|error| tag(error, Condition::ResourceRefused))?;
        Ok((decoded, rnaa_formats::edge_h5::EdgePlan::new(decoded)?))
    };
    let coefficient_bytes = coefficient_text_bytes(mode);
    let mut selected = edge_plan(coefficient_bytes)?;
    // Crossing into the filtered layout can raise the physical bound.
    if coefficient_bytes < MAX_COEFFICIENT_TEXT_BYTES
        && let Ok(full) = edge_plan(MAX_COEFFICIENT_TEXT_BYTES)
        && full.1.output_bytes() < selected.1.output_bytes()
    {
        selected = full;
    }
    let (decoded, plan) = selected;
    if statistics {
        let (memory, scratch) = super::edge_stats::estimates(shape.genes, edges);
        estimate.working_bytes = estimate.working_bytes.saturating_add(memory);
        estimate.pair_scratch_bytes = scratch;
        estimate.edge_scratch_bytes = Some(
            u64::try_from(edges.saturating_mul(super::edge_stats::SCRATCH_ROW_BYTES as u128))
                .context("edge scratch exceeds byte accounting")?,
        );
    }
    estimate.edge_tsv_bytes = Some(decoded);
    estimate.working_bytes = estimate
        .working_bytes
        .saturating_add(u128::from(plan.working_bytes()));
    estimate.output_bytes = u128::from(plan.output_bytes());
    Ok(())
}

const MAX_COEFFICIENT_TEXT_BYTES: u128 = 330;

fn coefficient_text_bytes(mode: &OutputMode) -> u128 {
    let OutputMode::Threshold { min_abs_r } = mode else {
        return MAX_COEFFICIENT_TEXT_BYTES;
    };
    let biased_exponent = (min_abs_r.to_bits() >> 52) & 0x7ff;
    if biased_exponent == 0 {
        return MAX_COEFFICIENT_TEXT_BYTES;
    }
    // The cutoff is at least 2^(-power). Since 2^3 < 10, every three
    // binary places can add at most one leading decimal zero. Allow for
    // sign, decimal point, 17 significant digits and a rounding boundary.
    let power = 1023_u64.saturating_sub(biased_exponent);
    (21 + u128::from(power.div_ceil(3))).min(MAX_COEFFICIENT_TEXT_BYTES)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::condition;

    #[test]
    fn threshold_budget_covers_fixed_decimal_coefficients() {
        for exponent in 0..=1023 {
            let first = exponent << 52;
            let cutoff = f64::from_bits(first);
            let budget = coefficient_text_bytes(&OutputMode::Threshold { min_abs_r: cutoff });
            for mantissa in [0, 1, (1 << 51) + 1, (1 << 52) - 1] {
                let coefficient = f64::from_bits(first | mantissa).min(1.0);
                for signed in [coefficient, -coefficient] {
                    let text = signed.to_string();
                    assert!(text.len() as u128 <= budget, "{signed:e}, {budget}");
                }
            }
        }
        assert_eq!(
            coefficient_text_bytes(&OutputMode::Threshold { min_abs_r: 0.6 }),
            22
        );
        assert_eq!(
            coefficient_text_bytes(&OutputMode::TopK { k: 50 }),
            MAX_COEFFICIENT_TEXT_BYTES
        );
    }

    #[test]
    fn narrower_threshold_does_not_increase_the_physical_reservation() -> Result<()> {
        let shape = Shape {
            genes: 4_000,
            samples: 12,
            max_id: 100,
            id_bytes: 400_000,
            ..Shape::default()
        };
        let limits = CorrelationLimits::default();
        let estimate = |min_abs_r| {
            limits.estimate_shape(
                shape,
                0,
                CorrelationMethod::Bicor,
                &OutputMode::Threshold { min_abs_r },
                1,
            )
        };
        let full = estimate(0.0)?;
        let compact = estimate(0.6)?;
        assert_eq!(compact.edge_tsv_bytes, full.edge_tsv_bytes);
        assert_eq!(compact.output_bytes, full.output_bytes);
        Ok(())
    }

    #[test]
    fn oversized_correlation_shapes_return_errors_without_wrapping_estimates() {
        let shape = Shape {
            genes: usize::MAX,
            samples: usize::MAX,
            max_id: 1,
            id_bytes: 0,
            header_bytes: 0,
            max_record_bytes: 0,
        };
        let error = CorrelationLimits::default()
            .estimate_shape(shape, 0, CorrelationMethod::Pearson, &OutputMode::Dense, 1)
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));

        let limits = CorrelationLimits {
            max_memory_mb: usize::MAX,
            max_output_mb: usize::MAX,
            ..CorrelationLimits::default()
        };
        let error = limits
            .estimate_shape(
                Shape {
                    samples: 2,
                    ..shape
                },
                0,
                CorrelationMethod::Pearson,
                &OutputMode::Threshold { min_abs_r: 0.5 },
                1,
            )
            .unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::ResourceRefused),
            "{error:#}"
        );
    }
}
