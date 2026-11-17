//! Benchmark access to correlation kernels on in-memory data.
//!
//! Not a stable API: it exists so `benches/kernels.rs` can time the numerical
//! code RNAA owns without files, catalogs or resource admission.
use super::{prepared::Prepared, residualize, stream};
use anyhow::Result;
use nalgebra::DMatrix;
use ndarray::Array2;
use rnaa_core::model::CorrelationMethod;
use std::collections::BinaryHeap;
use std::ops::Range;

/// Rows prepared for one correlation method (ranked, centred, scaled).
pub struct PreparedRows(Prepared);

pub fn prepare(rows: Vec<Vec<f64>>, method: CorrelationMethod) -> PreparedRows {
    PreparedRows(Prepared::new(rows, method))
}

/// One correlation tile with the production kernel.
pub fn tile(prepared: &PreparedRows, rows: Range<usize>, columns: Range<usize>) -> Array2<f64> {
    prepared.0.block(rows, columns)
}

/// Top-k selection over the full square in tiles of `block_rows`, as the
/// network stage does, without writing output. Returns retained edges.
pub fn top_k(prepared: &PreparedRows, k: usize, block_rows: usize) -> usize {
    let n = prepared.0.constant.len();
    let mut heaps = vec![BinaryHeap::new(); n];
    let mut start = 0;
    while start < n {
        let end = (start + block_rows).min(n);
        let mut column = 0;
        while column < n {
            let stop = (column + block_rows).min(n);
            let tile = prepared.0.block(start..end, column..stop);
            for (i, row) in tile.rows().into_iter().enumerate() {
                for (j, value) in row.iter().enumerate() {
                    let target = column + j;
                    if target != start + i && value.is_finite() {
                        stream::offer(
                            &mut heaps[start + i],
                            stream::Edge {
                                target,
                                value: *value,
                            },
                            k,
                        );
                    }
                }
            }
            column = stop;
        }
        start = end;
    }
    heaps.iter().map(BinaryHeap::len).sum()
}

/// Residualise every row against `design` (samples by covariates).
pub fn residualize(rows: &[Vec<f64>], design: &DMatrix<f64>) -> Result<Vec<Vec<f64>>> {
    let basis = residualize::residual_basis(design)?;
    Ok(rows
        .iter()
        .map(|row| residualize::residualize_row(row, basis.as_ref()))
        .collect())
}
