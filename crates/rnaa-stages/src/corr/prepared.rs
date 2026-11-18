//! Reusable row preparation and bounded calls into the pinned correlation engine.
use mincorr::{hellcor, kendall, rank_data};
use ndarray::{Array1, Array2, s};
use rayon::prelude::*;
use rnaa_core::model::CorrelationMethod;
use std::ops::Range;

pub(super) struct Prepared {
    values: Array2<f64>,
    method: CorrelationMethod,
    pub constant: Vec<bool>,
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
    if method == CorrelationMethod::Spearman {
        // Rank original values: scaling first can merge adjacent floating values.
        let ranks = rank_data(&Array1::from_vec(row.to_vec()));
        row.copy_from_slice(ranks.as_slice().expect("contiguous ranks"));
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
    pub fn correlations_with_checked(
        &self,
        row: &[f64],
        check: &impl Fn() -> anyhow::Result<()>,
    ) -> anyhow::Result<Vec<f64>> {
        check()?;
        assert_eq!(row.len(), self.values.ncols());
        let mut prepared = row.to_vec();
        prepare_dot(&mut prepared, self.method);
        let prepared = Array1::from_vec(prepared);
        self.values
            .rows()
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                if i % 256 == 0 {
                    check()?;
                }
                Ok(if self.constant[i] {
                    f64::NAN
                } else {
                    canonical(row.dot(&prepared))
                })
            })
            .collect()
    }
    pub fn new(rows: Vec<Vec<f64>>, method: CorrelationMethod) -> Self {
        Self::new_checked(rows, method, &|| Ok(())).expect("uncancellable matrix preparation")
    }
    pub fn new_checked(
        rows: Vec<Vec<f64>>,
        method: CorrelationMethod,
        check: &impl Fn() -> anyhow::Result<()>,
    ) -> anyhow::Result<Self> {
        check()?;
        let shape = (rows.len(), rows[0].len());
        let constant = rows
            .iter()
            .map(|row| {
                check()?;
                Ok(row.iter().all(|v| *v == row[0]))
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        let mut flat = Vec::with_capacity(shape.0 * shape.1);
        for row in rows {
            check()?;
            flat.extend(row);
        }
        let mut values = Array2::from_shape_vec(shape, flat).expect("validated matrix shape");
        if matches!(
            method,
            CorrelationMethod::Pearson | CorrelationMethod::Spearman | CorrelationMethod::Bicor
        ) {
            for mut row in values.rows_mut() {
                check()?;
                prepare_dot(row.as_slice_mut().expect("contiguous row"), method);
            }
        }
        check()?;
        Ok(Self {
            values,
            method,
            constant,
        })
    }

    /// One entry of `block`, bit for bit, for a dot-based method.
    pub fn value(&self, gene: usize, target: usize) -> f64 {
        debug_assert!(self.symmetric());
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

    /// Whether `block(a, b)` is the exact transpose of `block(b, a)`. Dot-based
    /// methods multiply the same pairs in the same order either way.
    pub fn symmetric(&self) -> bool {
        matches!(
            self.method,
            CorrelationMethod::Pearson | CorrelationMethod::Spearman | CorrelationMethod::Bicor
        )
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
        debug_assert!(self.symmetric());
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
                    .slice(s![rows.start + row..rows.start + row_end, ..]);
                let right = self
                    .values
                    .slice(s![cols.start + column..cols.start + column_end, ..]);
                left.dot(&right.t())
            })
            .collect::<Vec<_>>();
        let mut result = Array2::zeros((height, width));
        for (&(row, column), product) in panels.iter().zip(products) {
            result
                .slice_mut(s![
                    row..row + product.nrows(),
                    column..column + product.ncols()
                ])
                .assign(&product);
        }
        self.finish_block(&mut result, &rows, &cols);
        result
    }

    pub fn block(&self, rows: Range<usize>, cols: Range<usize>) -> Array2<f64> {
        let left = self.values.slice(s![rows.clone(), ..]);
        let right = self.values.slice(s![cols.clone(), ..]);
        let mut result = match self.method {
            CorrelationMethod::Kendall => kendall::correlation_cross_matrix(&left, &right),
            CorrelationMethod::Hellcor => hellcor::correlation_cross_matrix(&left, &right),
            _ => {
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
            }
        };
        self.finish_block(&mut result, &rows, &cols);
        result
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
