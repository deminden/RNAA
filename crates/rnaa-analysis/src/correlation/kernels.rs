//! Reusable row preparation and bounded calls into the pinned correlation engine.
use super::CorrelationMethod;
use anyhow::{Context, Result, bail};
use mincorr::{
    ChatterjeeParams, Correlator, Method, NanPolicy,
    engine::{
        fill_parallel,
        pairwise::{PairEngine, PairSide},
    },
    methods::dcor::DistanceCorrelation,
    prep::rank,
    stats::normal,
};
use ndarray::{Array1, Array2, ArrayView2, Axis, Slice};
use rayon::prelude::*;
use rnaa_runtime::Fence;
use std::ops::Range;

impl CorrelationMethod {
    fn uses_dot_product(self) -> bool {
        matches!(
            self,
            Self::Pearson | Self::Spearman | Self::Bicor | Self::GaussianRank
        )
    }

    /// The engine can cache two pair-sign bitsets per Kendall row. A smaller
    /// tail tile may still use them when a full tile exceeds the engine budget.
    pub fn kendall_bitset_bytes(self, rows: u128, samples: u128) -> u128 {
        if self != Self::Kendall {
            return 0;
        }
        let pairs = samples.saturating_mul(samples.saturating_sub(1)) / 2;
        rows.saturating_mul(pairs.div_ceil(64))
            .saturating_mul(16)
            .min(mincorr::methods::kendall::bitset::BUDGET_BYTES as u128)
    }
}

pub struct Prepared {
    values: Array2<f64>,
    method: CorrelationMethod,
    constant: Vec<bool>,
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_unstable_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len().is_multiple_of(2) {
        values[mid - 1] * 0.5 + values[mid] * 0.5
    } else {
        values[mid]
    }
}

fn unit_length(row: &mut [f64]) {
    let norm = row.iter().map(|v| v * v).sum::<f64>().sqrt();
    if norm > 0.0 && norm.is_finite() {
        for value in row {
            *value /= norm;
        }
    } else {
        row.fill(f64::NAN);
    }
}

fn prepare_dot(row: &mut [f64], method: CorrelationMethod) {
    if matches!(
        method,
        CorrelationMethod::Spearman | CorrelationMethod::GaussianRank
    ) {
        // Rank original values: scaling first can merge adjacent floating values.
        let mut ranks = vec![0.0; row.len()];
        let mut order = Vec::new();
        rank::sort_order(row, &mut order);
        rank::average_ranks(
            rank::Sorted {
                x: row,
                order: &order,
            },
            &mut ranks,
        );
        if method == CorrelationMethod::GaussianRank {
            let denominator = row.len() as f64 + 1.0;
            for rank in &mut ranks {
                *rank = normal::quantile(*rank / denominator);
            }
        }
        row.copy_from_slice(&ranks);
    }
    // Scaling first avoids overflow while preserving these affine-invariant methods.
    let scale = row.iter().map(|value| value.abs()).fold(0.0_f64, f64::max);
    if scale > 0.0 {
        for value in row.iter_mut() {
            *value /= scale;
        }
    }
    if method == CorrelationMethod::Bicor {
        // WGCNA defaults: maxPOutliers=1, cosine=FALSE, individual Pearson fallback.
        // With maxPOutliers=1 the extra outlier-quantile rescaling is the identity.
        let center = median(&mut row.to_vec());
        let mad = median(
            &mut row
                .iter()
                .map(|value| (value - center).abs())
                .collect::<Vec<_>>(),
        );
        if mad > 0.0 {
            for value in row.iter_mut() {
                let deviation = *value - center;
                let u = (deviation / (9.0 * mad)).abs().min(1.0);
                *value = deviation * (1.0 - u * u).powi(2);
            }
            unit_length(row);
            return;
        }
    }
    let center = row.iter().sum::<f64>() / row.len() as f64;
    for value in row.iter_mut() {
        *value -= center;
    }
    unit_length(row);
}

impl Prepared {
    pub fn correlations_with(&self, row: &[f64], fence: &Fence<'_>) -> anyhow::Result<Vec<f64>> {
        fence.poll()?;
        if !self.uses_dot_product()
            || row.len() != self.values.ncols()
            || row.iter().any(|v| !v.is_finite())
        {
            bail!(
                "correlation requires a finite row matching the prepared sample dimensions and a dot-based method"
            );
        }
        let mut prepared = row.to_vec();
        prepare_dot(&mut prepared, self.method);
        let prepared = Array1::from_vec(prepared);
        self.values
            .rows()
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                fence.check()?;
                Ok(if self.constant[i] {
                    f64::NAN
                } else {
                    canonical(row.dot(&prepared))
                })
            })
            .collect()
    }
    pub fn new<R: AsRef<[f64]>>(
        rows: impl IntoIterator<Item = R, IntoIter: ExactSizeIterator>,
        method: CorrelationMethod,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        let mut rows = rows.into_iter().peekable();
        let columns = rows.peek().map_or(0, |row| row.as_ref().len());
        if columns == 0 {
            bail!("correlation requires a nonempty matrix");
        }
        let shape = (rows.len(), columns);
        let cells = shape
            .0
            .checked_mul(columns)
            .context("correlation matrix shape overflow")?;
        let mut flat = Vec::with_capacity(cells);
        for row in rows {
            fence.check()?;
            let row = row.as_ref();
            if row.len() != columns {
                bail!("correlation requires finite rows with matching sample dimensions");
            }
            flat.extend_from_slice(row);
        }
        Self::prepare(flat, columns, method, None, fence)
    }

    /// Prepare an owned row-major matrix in place on the caller's worker pool.
    pub fn from_flat(
        values: Vec<f64>,
        columns: usize,
        method: CorrelationMethod,
        pool: &rayon::ThreadPool,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        Self::prepare(values, columns, method, Some(pool), fence)
    }

    fn prepare(
        mut values: Vec<f64>,
        columns: usize,
        method: CorrelationMethod,
        pool: Option<&rayon::ThreadPool>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        if values.is_empty() || columns == 0 {
            bail!("correlation requires a nonempty matrix");
        }
        if !values.len().is_multiple_of(columns) {
            bail!("correlation requires finite rows with matching sample dimensions");
        }
        if columns > u32::MAX as usize {
            bail!("correlation has too many observations to index");
        }
        let prepare_row = |row: &mut [f64]| {
            if row.len() >= 8192 {
                fence.poll()?;
            } else {
                fence.check()?;
            }
            if row.iter().any(|v| !v.is_finite()) {
                bail!("correlation requires finite rows with matching sample dimensions");
            }
            let constant = row.iter().all(|v| *v == row[0]);
            if method.uses_dot_product() {
                prepare_dot(row, method);
            }
            Ok(constant)
        };
        let constant: Vec<_> = match pool {
            Some(pool) if pool.current_num_threads() > 1 => pool.install(|| {
                values
                    .par_chunks_exact_mut(columns)
                    .map(prepare_row)
                    .collect::<Result<_>>()
            }),
            _ => values
                .chunks_exact_mut(columns)
                .map(prepare_row)
                .collect::<Result<_>>(),
        }?;
        fence.poll()?;
        let values = Array2::from_shape_vec((constant.len(), columns), values)
            .context("correlation matrix shape overflow")?;
        Ok(Self {
            values,
            method,
            constant,
        })
    }

    pub fn constant_rows(&self) -> &[bool] {
        &self.constant
    }

    /// One entry of `block`, bit for bit, for a dot-based method.
    /// Indices refer to the prepared rows.
    pub fn value(&self, gene: usize, target: usize) -> f64 {
        debug_assert!(self.uses_dot_product());
        if self.constant[gene] || self.constant[target] {
            return f64::NAN;
        }
        let value = self.values.row(gene).dot(&self.values.row(target));
        if !value.is_finite() {
            f64::NAN
        } else if gene == target {
            1.0
        } else {
            canonical(value)
        }
    }

    /// Whether the blocked matrix-product shortcut is available.
    pub fn uses_dot_product(&self) -> bool {
        self.method.uses_dot_product()
    }

    /// Largest possible difference between an entry of [`Prepared::block_fast`]
    /// and the same entry of [`Prepared::block`], for a dot-based method.
    ///
    /// Rows have unit length, so `sum |a_i b_i| <= 1` and any summation order
    /// of an `m`-term dot product is within `gamma_m ~ m * eps` of the exact
    /// value; two orders differ by at most twice that. `canonical` clamps
    /// (1-Lipschitz) and may snap each side by at most 8 eps. The bound used
    /// doubles the summation term and adds 32 eps.
    pub fn approximation_tolerance(&self) -> f64 {
        (4.0 * self.values.ncols() as f64 + 32.0) * f64::EPSILON
    }

    /// A tile for a dot-based method from blocked matrix products. Entries
    /// differ from [`Prepared::block`] by at most
    /// [`Prepared::approximation_tolerance`]; undefined entries and the
    /// diagonal are exactly the same. Callers recompute with
    /// [`Prepared::value`] wherever a decision depends on the last bits.
    pub fn block_fast(&self, rows: Range<usize>, cols: Range<usize>) -> Array2<f64> {
        debug_assert!(self.uses_dot_product());
        // Small panels keep every thread busy on a block_rows-high tile.
        const PANEL_ROWS: usize = 64;
        const PANEL_COLUMNS: usize = 256;
        let (height, width) = (rows.len(), cols.len());
        let panels = (0..height)
            .step_by(PANEL_ROWS)
            .flat_map(|row| {
                (0..width)
                    .step_by(PANEL_COLUMNS)
                    .map(move |column| (row, column))
            })
            .collect::<Vec<_>>();
        let products = panels
            .par_iter()
            .map(|&(row, column)| {
                let row_end = (row + PANEL_ROWS).min(height);
                let column_end = (column + PANEL_COLUMNS).min(width);
                let left = self
                    .values
                    .slice_axis(Axis(0), Slice::from(rows.start + row..rows.start + row_end));
                let right = self.values.slice_axis(
                    Axis(0),
                    Slice::from(cols.start + column..cols.start + column_end),
                );
                left.dot(&right.t())
            })
            .collect::<Vec<_>>();
        let mut result = Array2::zeros((height, width));
        for (&(row, column), product) in panels.iter().zip(products) {
            let mut panel = result.view_mut();
            panel.slice_axis_inplace(Axis(0), Slice::from(row..row + product.nrows()));
            panel.slice_axis_inplace(Axis(1), Slice::from(column..column + product.ncols()));
            panel.assign(&product);
        }
        self.finish_block(&mut result, &rows, &cols);
        result
    }

    /// Compute a tile whose transpose is exact even across differently shaped tiles.
    pub fn block(&self, rows: Range<usize>, cols: Range<usize>) -> Result<Array2<f64>> {
        if rows.is_empty() || cols.is_empty() {
            return Ok(Array2::zeros((rows.len(), cols.len())));
        }
        let method = match self.method {
            CorrelationMethod::Kendall => Some(Method::Kendall),
            CorrelationMethod::Hellcor => Some(Method::Hellcor(Default::default())),
            CorrelationMethod::Dcor => Some(Method::DistanceCorrelation),
            CorrelationMethod::Xi => Some(Method::Chatterjee(ChatterjeeParams { symmetric: true })),
            _ => None,
        };
        let mut result = if let Some(method) = method {
            self.native_tile(&rows, &cols, method)?
        } else {
            let left = self.values.slice_axis(Axis(0), Slice::from(rows.clone()));
            let right = self.values.slice_axis(Axis(0), Slice::from(cols.clone()));
            let mut result = Array2::zeros((rows.len(), cols.len()));
            result
                .as_slice_mut()
                .expect("contiguous tile")
                .par_chunks_mut(cols.len())
                .enumerate()
                .for_each(|(i, output)| {
                    for (j, value) in output.iter_mut().enumerate() {
                        // A fixed-length vector dot keeps rounding independent of
                        // tile dimensions, preserving edge ties across allocations.
                        *value = left.row(i).dot(&right.row(j));
                    }
                });
            result
        };
        self.finish_block(&mut result, &rows, &cols);
        Ok(result)
    }

    fn native_tile(
        &self,
        rows: &Range<usize>,
        cols: &Range<usize>,
        method: Method,
    ) -> Result<Array2<f64>> {
        let distance = matches!(method, Method::DistanceCorrelation);
        let correlator = Correlator::new(method);
        let evaluate = |rows: Range<usize>, cols: Range<usize>| {
            let left = self.values.slice_axis(Axis(0), Slice::from(rows.clone()));
            let right =
                (rows != cols).then(|| self.values.slice_axis(Axis(0), Slice::from(cols.clone())));
            if distance {
                return distance_tile(left, right);
            }
            let output = match right {
                Some(right) => correlator.cross(left, right),
                None => correlator.full(left),
            }?;
            Ok::<_, anyhow::Error>(output.corr)
        };
        let common = rows.start.max(cols.start)..rows.end.min(cols.end);
        if rows == cols || common.is_empty() {
            return evaluate(rows.clone(), cols.clone());
        }
        // Evaluate the overlapping square once per unordered pair. The
        // engine handles orientation in each of the disjoint rectangles.
        let segments = |range: &Range<usize>| {
            [
                range.start..common.start,
                common.clone(),
                common.end..range.end,
            ]
            .into_iter()
            .filter(|part| !part.is_empty())
        };
        let mut output = Array2::zeros((rows.len(), cols.len()));
        for row in segments(rows) {
            for col in segments(cols) {
                let row_offset = row.start - rows.start..row.end - rows.start;
                let col_offset = col.start - cols.start..col.end - cols.start;
                let mut piece = output.slice_axis_mut(Axis(0), Slice::from(row_offset));
                piece.slice_axis_inplace(Axis(1), Slice::from(col_offset));
                piece.assign(&evaluate(row.clone(), col)?);
            }
        }
        Ok(output)
    }

    /// Undefined pairs become NaN, the diagonal 1, everything else canonical.
    fn finish_block(&self, result: &mut Array2<f64>, rows: &Range<usize>, cols: &Range<usize>) {
        for ((i, j), value) in result.indexed_iter_mut() {
            let (gene, target) = (rows.start + i, cols.start + j);
            if self.constant[gene] || self.constant[target] || !value.is_finite() {
                *value = f64::NAN;
            } else if gene == target {
                *value = 1.0;
            } else {
                *value = canonical(*value);
            }
        }
    }
}

/// Distance correlation pair by pair. With few samples the engine's own entry
/// point uses a matrix product for tiles of 32 or more rows, so the last bits
/// of a value would depend on the tile that contains it.
fn distance_tile(
    left: ArrayView2<'_, f64>,
    right: Option<ArrayView2<'_, f64>>,
) -> Result<Array2<f64>> {
    let kernel = DistanceCorrelation;
    let height = left.nrows();
    let width = right.map_or(height, |right| right.nrows());
    let shared = ();
    let side = |rows| PairSide::build(&kernel, &shared, rows, NanPolicy::Error);
    let square = right.is_none();
    let engine = PairEngine::new(&kernel, &shared, side(left)?, right.map(side).transpose()?);
    let mut tile = Array2::zeros((height, width));
    fill_parallel(
        &engine,
        0..height,
        tile.as_slice_mut().expect("contiguous tile"),
        None,
        square,
    );
    if square {
        for row in 1..height {
            for column in 0..row {
                tile[[row, column]] = tile[[column, row]];
            }
        }
    }
    Ok(tile)
}

fn canonical(value: f64) -> f64 {
    if !value.is_finite() {
        return f64::NAN;
    }
    let value = value.clamp(-1.0, 1.0);
    if 1.0 - value.abs() <= 8.0 * f64::EPSILON {
        value.signum()
    } else {
        value
    }
}

#[cfg(test)]
mod tests;
