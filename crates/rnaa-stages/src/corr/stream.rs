//! Deterministic row-major output with bounded tiles and row stripes.
use super::prepared::Prepared;
mod output;
use anyhow::Result;
use output::Sink;
use rnaa_core::model::OutputMode;
use std::{
    cmp::Ordering,
    collections::BinaryHeap,
    io::{self, Write},
    path::Path,
};

pub(super) struct OutputBudget<W> {
    inner: W,
    remaining: u64,
}

impl<W> OutputBudget<W> {
    pub(super) fn new(inner: W, remaining: u64) -> Self {
        Self { inner, remaining }
    }
}

impl<W: Write> Write for OutputBudget<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.len() as u64 > self.remaining {
            return Err(io::Error::other(
                "correlation output exceeded its reserved byte limit",
            ));
        }
        let written = self.inner.write(bytes)?;
        self.remaining -= written as u64;
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[derive(Copy, Clone)]
pub(super) struct Edge {
    pub(super) target: usize,
    pub(super) value: f64,
}

pub(super) fn offer(heap: &mut BinaryHeap<Edge>, edge: Edge, k: usize) {
    if k == 0 {
        return;
    }
    if heap.len() < k {
        heap.push(edge);
    } else if edge < *heap.peek().expect("nonempty edge heap") {
        *heap.peek_mut().expect("nonempty edge heap") = edge;
    }
}
impl PartialEq for Edge {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Edge {}
impl PartialOrd for Edge {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Edge {
    fn cmp(&self, other: &Self) -> Ordering {
        // Heap root is the worst retained edge: smallest magnitude, last target.
        other
            .value
            .abs()
            .total_cmp(&self.value.abs())
            .then(self.target.cmp(&other.target))
    }
}

#[derive(Default, serde::Serialize)]
pub(super) struct Statistics {
    pub evaluated_entries: u64,
    pub undefined_entries: u64,
    pub peak_block_entries: usize,
    pub peak_retained_edges: usize,
    pub peak_stripe_entries: usize,
}

/// Columns per tile. Values do not depend on tile shape (each entry is one
/// fixed-length dot product), so tiles are wide to amortise scheduling; the
/// row count still follows `block_rows`.
pub(super) fn column_width(block_rows: usize, genes: usize) -> usize {
    block_rows
        .saturating_mul(16)
        .clamp(1, 4096)
        .min(genes.max(1))
}

/// Offer `edge` to `heap` unless it is a self-pair or undefined.
fn offer_defined(heap: &mut BinaryHeap<Edge>, gene: usize, edge: Edge, k: usize) {
    if edge.target != gene && edge.value.is_finite() {
        offer(heap, edge, k);
    }
}

/// Turns approximate tile values (from [`Prepared::block_fast`]) into the
/// exact decisions the reference kernel would make: a value is recomputed
/// with [`Prepared::value`] whenever its last bits could change the pair-count
/// bin or whether it enters a heap, and only exact values are retained.
struct Refine<'a> {
    prepared: &'a Prepared,
    tolerance: f64,
}

impl Refine<'_> {
    fn exact(&self, a: usize, b: usize) -> f64 {
        self.prepared.value(a.min(b), a.max(b))
    }

    fn count(
        &self,
        counts: &super::edge_stats::PairCounts,
        gene: usize,
        target: usize,
        approx: f64,
    ) {
        if !approx.is_finite() {
            return;
        }
        let low = super::edge_stats::bin((approx.abs() - self.tolerance).max(0.0));
        let high = super::edge_stats::bin(approx.abs() + self.tolerance);
        counts.add(if low == high {
            approx
        } else {
            self.exact(gene, target)
        });
    }

    fn offer(
        &self,
        heap: &mut BinaryHeap<Edge>,
        owner: usize,
        other: usize,
        approx: f64,
        k: usize,
    ) {
        if k == 0 || other == owner || !approx.is_finite() {
            return;
        }
        // An exact value is at most `tolerance` above the approximation; skip
        // only pairs that could not beat the retained worst edge even then.
        if heap.len() >= k
            && approx.abs() + self.tolerance < heap.peek().expect("nonempty edge heap").value.abs()
        {
            return;
        }
        let value = self.exact(owner, other);
        offer_defined(
            heap,
            owner,
            Edge {
                target: other,
                value,
            },
            k,
        );
    }
}

/// Where a correlation table goes, in which form, and its byte allowance.
pub(super) struct Target<'a> {
    pub path: &'a Path,
    pub mode: &'a OutputMode,
    pub budget: u64,
}

pub(super) fn write(
    target: Target<'_>,
    genes: &[String],
    prepared: &Prepared,
    block_rows: usize,
    pool: &rayon::ThreadPool,
    counts: Option<&super::edge_stats::PairCounts>,
    check: &impl Fn() -> Result<()>,
) -> Result<Statistics> {
    let Target {
        path,
        mode,
        budget: output_budget,
    } = target;
    let _phase = rnaa_runtime::metrics::phase("corr.tiles");
    check()?;
    let n = genes.len();
    let mut writer = Sink::create(path, genes, mode, output_budget, check)?;
    let mut statistics = Statistics::default();
    let k = match mode {
        OutputMode::TopK { k } => (*k).min(n - 1),
        _ => 0,
    };
    let width = column_width(block_rows, n);
    // Top-k over a symmetric kernel computes each unordered pair once and
    // offers it to both rows. The heap order is total (magnitude, then target),
    // so the retained set does not depend on the order of offers.
    let symmetric = k > 0 && prepared.symmetric();
    // Symmetric top-k tiles come from blocked matrix products and are refined
    // to reference-kernel values where a decision depends on them.
    let refine = symmetric.then(|| Refine {
        prepared,
        tolerance: prepared.approximation_tolerance(),
    });
    let mut heaps = if symmetric {
        vec![BinaryHeap::<Edge>::new(); n]
    } else {
        Vec::new()
    };
    for start in (0..n).step_by(block_rows) {
        check()?;
        let end = (start + block_rows).min(n);
        if !symmetric {
            heaps = (start..end).map(|_| BinaryHeap::new()).collect();
        }
        let offset = if symmetric { 0 } else { start };
        let mut stripes = vec![Vec::<Edge>::new(); end - start];
        let first_column = if symmetric || matches!(mode, OutputMode::Threshold { .. }) {
            start
        } else {
            0
        };
        for j in (first_column..n).step_by(width) {
            check()?;
            let column_end = (j + width).min(n);
            let block = pool.install(|| {
                if refine.is_some() {
                    prepared.block_fast(start..end, j..column_end)
                } else {
                    prepared.block(start..end, j..column_end)
                }
            });
            statistics.peak_block_entries = statistics.peak_block_entries.max(block.len());
            statistics.evaluated_entries += block.len() as u64;
            let tile = Tile {
                block: &block,
                start,
                column: j,
            };
            statistics.undefined_entries += stripe_tile(&tile, &mut stripes, mode, counts, pool);
            if k == 0 {
                continue;
            }
            offer_rows(
                &tile,
                &mut heaps[start - offset..end - offset],
                k,
                Offers {
                    symmetric,
                    counts,
                    refine: refine.as_ref(),
                },
                pool,
            );
            if symmetric {
                offer_mirrored(&tile, &mut heaps[j..column_end], k, refine.as_ref(), pool);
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
                stripe = std::mem::take(&mut heaps[gene - offset]).into_vec();
                stripe.sort();
            }
            writer.row(&genes[gene], &stripe, genes, check)?;
        }
    }
    check()?;
    writer.finish(genes, check)?;
    Ok(statistics)
}

/// One computed tile: rows from `start`, columns from `column`.
struct Tile<'a> {
    block: &'a ndarray::Array2<f64>,
    start: usize,
    column: usize,
}

/// Append dense or threshold edges of each row to its stripe, counting pairs
/// for edge statistics; returns the number of undefined coefficients.
fn stripe_tile(
    tile: &Tile<'_>,
    stripes: &mut [Vec<Edge>],
    mode: &OutputMode,
    counts: Option<&super::edge_stats::PairCounts>,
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
                            if let Some(counts) = counts.filter(|_| target > gene) {
                                counts.add(value);
                            }
                            (target > gene && value.is_finite() && value.abs() >= *min_abs_r)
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

/// How a tile's values are offered and counted.
#[derive(Clone, Copy)]
struct Offers<'a> {
    symmetric: bool,
    counts: Option<&'a super::edge_stats::PairCounts>,
    /// Present when tile values are approximate.
    refine: Option<&'a Refine<'a>>,
}

/// Offer each row's values to its own heap, in parallel over rows.
fn offer_rows(
    tile: &Tile<'_>,
    heaps: &mut [BinaryHeap<Edge>],
    k: usize,
    offers: Offers<'_>,
    pool: &rayon::ThreadPool,
) {
    let Offers {
        symmetric,
        counts,
        refine,
    } = offers;
    use ndarray::Axis;
    use rayon::prelude::*;
    let Tile {
        block,
        start,
        column: j,
    } = *tile;
    pool.install(|| {
        heaps
            .par_iter_mut()
            .zip(block.axis_iter(Axis(0)).into_par_iter())
            .enumerate()
            .for_each(|(row, (heap, values))| {
                let gene = start + row;
                for (column, &value) in values.iter().enumerate() {
                    let target = j + column;
                    if let Some(counts) = counts.filter(|_| target > gene) {
                        match refine {
                            Some(refine) => refine.count(counts, gene, target, value),
                            None => counts.add(value),
                        }
                    }
                    if !symmetric || target > gene {
                        match refine {
                            Some(refine) => refine.offer(heap, gene, target, value, k),
                            None => offer_defined(heap, gene, Edge { target, value }, k),
                        }
                    }
                }
            })
    });
}

/// Offer the mirrored pairs to the tile columns' heaps, in parallel over
/// columns.
fn offer_mirrored(
    tile: &Tile<'_>,
    heaps: &mut [BinaryHeap<Edge>],
    k: usize,
    refine: Option<&Refine<'_>>,
    pool: &rayon::ThreadPool,
) {
    use ndarray::Axis;
    use rayon::prelude::*;
    let Tile {
        block,
        start,
        column: j,
    } = *tile;
    pool.install(|| {
        heaps
            .par_iter_mut()
            .zip(block.axis_iter(Axis(1)).into_par_iter())
            .enumerate()
            .for_each(|(column, (heap, values))| {
                let target = j + column;
                for (row, &value) in values.iter().enumerate() {
                    let gene = start + row;
                    if gene < target {
                        match refine {
                            Some(refine) => refine.offer(heap, target, gene, value, k),
                            None => offer_defined(
                                heap,
                                target,
                                Edge {
                                    target: gene,
                                    value,
                                },
                                k,
                            ),
                        }
                    }
                }
            })
    });
}

#[cfg(test)]
mod tests;
