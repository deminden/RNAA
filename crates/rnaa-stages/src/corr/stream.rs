//! Deterministic row-major output with bounded tiles and row stripes.
use super::{Prepared, edge_stats::PairPValues};
use rnaa_analysis::correlation::top_k::{Edge, column_width, offer_tile};
use rnaa_storage::Fence;
mod output;
use anyhow::Result;
use output::Sink;
use rnaa_storage::model::OutputMode;
use std::{collections::BinaryHeap, path::Path};

#[derive(Default, serde::Serialize)]
pub(super) struct Statistics {
    pub evaluated_entries: u64,
    pub undefined_entries: u64,
    pub peak_block_entries: usize,
    pub peak_retained_edges: usize,
    pub peak_stripe_entries: usize,
}

/// Turns approximate tile values (from [`Prepared::block_fast`]) into the
/// exact decisions the reference kernel would make. Use the approximation to
/// rule candidates out, and recompute candidates before retaining them.
struct Refine<'a> {
    prepared: &'a Prepared,
    tolerance: f64,
}

impl Refine<'_> {
    fn exact(&self, a: usize, b: usize) -> f64 {
        self.prepared.value(a.min(b), a.max(b))
    }

    fn candidate(
        &self,
        owner: usize,
        mut edge: Edge,
        heap: &BinaryHeap<Edge>,
        k: usize,
    ) -> Option<Edge> {
        // An exact value is at most `tolerance` above the approximation; skip
        // only pairs that could not beat the retained worst edge even then.
        if heap.len() >= k
            && edge.value.abs() + self.tolerance
                < heap.peek().expect("nonempty edge heap").value.abs()
        {
            return None;
        }
        edge.value = self.exact(owner, edge.target);
        edge.value.is_finite().then_some(edge)
    }
}

/// Where a correlation table goes, in which form, and its byte allowance.
pub(super) struct Target<'a> {
    pub path: &'a Path,
    pub mode: &'a OutputMode,
    pub budget: u64,
    pub edge_plan: Option<rnaa_formats::edge_h5::EdgePlan>,
}

pub(super) fn write(
    target: Target<'_>,
    genes: &[String],
    prepared: &Prepared,
    block_rows: usize,
    pool: &rayon::ThreadPool,
    mut pairs: Option<&mut PairPValues<'_>>,
    fence: &Fence<'_>,
) -> Result<Statistics> {
    let mode = target.mode;
    let _phase = rnaa_runtime::metrics::phase("corr.tiles");
    fence.poll()?;
    let n = genes.len();
    let mut writer = Sink::create(target, genes, fence)?;
    let mut statistics = Statistics::default();
    let k = match mode {
        OutputMode::TopK { k } => (*k).min(n - 1),
        _ => 0,
    };
    let width = column_width(block_rows, n);
    // Top-k computes each unordered pair once outside the diagonal tiles and
    // offers it to both rows. The heap order is total (magnitude, then target),
    // so the retained set does not depend on the order of offers.
    let threshold = matches!(mode, OutputMode::Threshold { min_abs_r } if *min_abs_r > 0.0);
    // All-pair p-values require reference coefficients even for pairs the
    // selector drops. A zero cutoff also needs every defined coefficient.
    let refine = (prepared.uses_dot_product()
        && (k > 0 || threshold)
        && pairs
            .as_ref()
            .is_none_or(|pairs| !pairs.needs_exact_coefficients()))
    .then(|| Refine {
        prepared,
        tolerance: prepared.approximation_tolerance(),
    });
    let mut heaps = if k > 0 {
        vec![BinaryHeap::<Edge>::new(); n]
    } else {
        Vec::new()
    };
    for start in (0..n).step_by(block_rows) {
        fence.poll()?;
        let end = (start + block_rows).min(n);
        let mut stripes = vec![Vec::<Edge>::new(); end - start];
        let first_column = if matches!(mode, OutputMode::Dense) {
            0
        } else {
            start
        };
        for j in (first_column..n).step_by(width) {
            fence.poll()?;
            let column_end = (j + width).min(n);
            let mut block = pool.install(|| {
                if refine.is_some() {
                    Ok(prepared.block_fast(start..end, j..column_end))
                } else {
                    prepared.block(start..end, j..column_end)
                }
            })?;
            statistics.peak_block_entries = statistics.peak_block_entries.max(block.len());
            statistics.evaluated_entries += block.len() as u64;
            let tile = Tile {
                block: &block,
                start,
                column: j,
            };
            statistics.undefined_entries +=
                stripe_tile(&tile, &mut stripes, mode, refine.as_ref(), pool);
            if k > 0 {
                pool.install(|| {
                    offer_tile(
                        block.view(),
                        (start, j),
                        &mut heaps,
                        k,
                        fence,
                        |gene, edge, heap| match &refine {
                            Some(refine) => refine.candidate(gene, edge, heap, k),
                            None => Some(edge),
                        },
                    )
                })?;
            }
            if let Some(pairs) = pairs.as_deref_mut() {
                pairs.add_tile(&mut block, start, j, pool, fence)?;
            }
        }
        // Rows of this block are complete: earlier blocks offered their pairs
        // with these rows, and this block covered every later column.
        let retained = heaps.iter().map(BinaryHeap::len).sum::<usize>();
        statistics.peak_retained_edges = statistics.peak_retained_edges.max(retained);
        statistics.peak_stripe_entries = statistics
            .peak_stripe_entries
            .max(stripes.iter().map(Vec::len).sum());
        for (row, mut stripe) in stripes.into_iter().enumerate() {
            let gene = start + row;
            if k > 0 {
                stripe = std::mem::take(&mut heaps[gene]).into_vec();
                stripe.sort();
            }
            writer.row(&genes[gene], &stripe, genes, fence)?;
        }
    }
    fence.poll()?;
    writer.finish(genes, fence)?;
    Ok(statistics)
}

/// One computed tile: rows from `start`, columns from `column`.
struct Tile<'a> {
    block: &'a ndarray::Array2<f64>,
    start: usize,
    column: usize,
}

/// Append dense or threshold edges of each row to its stripe and count
/// undefined coefficients.
fn stripe_tile(
    tile: &Tile<'_>,
    stripes: &mut [Vec<Edge>],
    mode: &OutputMode,
    refine: Option<&Refine<'_>>,
    pool: &rayon::ThreadPool,
) -> u64 {
    use ndarray::Axis;
    use rayon::prelude::*;
    let Tile {
        block,
        start,
        column: j,
    } = *tile;
    pool.install(|| {
        block
            .axis_iter(Axis(0))
            .into_par_iter()
            .zip(stripes.par_iter_mut())
            .enumerate()
            .map(|(row, (values, stripe))| {
                let undefined = values.iter().filter(|value| !value.is_finite()).count() as u64;
                match mode {
                    OutputMode::Dense => {
                        stripe.extend(values.iter().enumerate().map(|(column, &value)| Edge {
                            target: j + column,
                            value,
                        }));
                    }
                    OutputMode::Threshold { min_abs_r } => {
                        let gene = start + row;
                        stripe.extend(values.iter().enumerate().filter_map(|(column, &value)| {
                            let target = j + column;
                            if target <= gene {
                                return None;
                            }
                            let value = match refine {
                                Some(refine) if value.abs() + refine.tolerance >= *min_abs_r => {
                                    refine.exact(gene, target)
                                }
                                Some(_) => return None,
                                None => value,
                            };
                            (value.is_finite() && value.abs() >= *min_abs_r)
                                .then_some(Edge { target, value })
                        }));
                    }
                    OutputMode::TopK { .. } => {}
                }
                undefined
            })
            .sum::<u64>()
    })
}

#[cfg(test)]
mod tests;
