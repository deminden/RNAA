//! Benchmark access to correlation kernels on in-memory data.
//!
//! Not a stable API: it exists so `benches/kernels.rs` can time the numerical
//! code RNAA owns without files, catalogs or resource admission.
use super::{prepared::Prepared, residualize, stream};
use anyhow::Result;
use nalgebra::DMatrix;
use ndarray::Array2;
use rnaa_core::model::CorrelationMethod;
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

/// The production top-k stage (tiles, selection and TSV output) writing to
/// `path`. Returns retained edges.
pub fn top_k(
    prepared: &PreparedRows,
    k: usize,
    block_rows: usize,
    path: &std::path::Path,
    pool: &rayon::ThreadPool,
) -> Result<u64> {
    let genes = (0..prepared.0.constant.len())
        .map(|gene| format!("G{gene:06}"))
        .collect::<Vec<_>>();
    stream::write(
        stream::Target {
            path,
            mode: &rnaa_core::model::OutputMode::TopK { k },
            budget: u64::MAX,
        },
        &genes,
        &prepared.0,
        block_rows,
        pool,
        None,
        &|| Ok(()),
    )?;
    Ok((genes.len() * k.min(genes.len() - 1)) as u64)
}

/// Residualise every row against `design` (samples by covariates).
pub fn residualize(rows: &[Vec<f64>], design: &DMatrix<f64>) -> Result<Vec<Vec<f64>>> {
    let basis = residualize::residual_basis(design)?;
    Ok(rows
        .iter()
        .map(|row| residualize::residualize_row(row, basis.as_ref()))
        .collect())
}
