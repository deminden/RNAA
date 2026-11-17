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
    use ndarray::Axis;
    use rayon::prelude::*;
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
            let block = pool.install(|| prepared.block(start..end, j..column_end));
            statistics.peak_block_entries = statistics.peak_block_entries.max(block.len());
            statistics.evaluated_entries += block.len() as u64;
            let rows = block.axis_iter(Axis(0));
            statistics.undefined_entries += pool.install(|| {
                rows.into_par_iter()
                    .zip(stripes.par_iter_mut())
                    .enumerate()
                    .map(|(row, (values, stripe))| {
                        values.iter().filter(|value| !value.is_finite()).count() as u64
                            + match mode {
                                OutputMode::Dense => {
                                    stripe.extend(values.iter().enumerate().map(
                                        |(column, &value)| Edge {
                                            target: j + column,
                                            value,
                                        },
                                    ));
                                    0
                                }
                                OutputMode::Threshold { min_abs_r } => {
                                    let gene = start + row;
                                    stripe.extend(values.iter().enumerate().filter_map(
                                        |(column, &value)| {
                                            let target = j + column;
                                            if let Some(counts) = counts.filter(|_| target > gene) {
                                                counts.add(value);
                                            }
                                            (target > gene
                                                && value.is_finite()
                                                && value.abs() >= *min_abs_r)
                                                .then_some(Edge { target, value })
                                        },
                                    ));
                                    0
                                }
                                OutputMode::TopK { .. } => 0,
                            }
                    })
                    .sum::<u64>()
            });
            if k == 0 {
                continue;
            }
            // Each row's own heap, in parallel over rows.
            pool.install(|| {
                heaps[start - offset..end - offset]
                    .par_iter_mut()
                    .zip(block.axis_iter(Axis(0)).into_par_iter())
                    .enumerate()
                    .for_each(|(row, (heap, values))| {
                        let gene = start + row;
                        for (column, &value) in values.iter().enumerate() {
                            let target = j + column;
                            if let Some(counts) = counts.filter(|_| target > gene) {
                                counts.add(value);
                            }
                            if !symmetric || target > gene {
                                offer_defined(heap, gene, Edge { target, value }, k);
                            }
                        }
                    })
            });
            if symmetric {
                // The mirrored pairs, in parallel over the tile's columns.
                pool.install(|| {
                    heaps[j..column_end]
                        .par_iter_mut()
                        .zip(block.axis_iter(Axis(1)).into_par_iter())
                        .enumerate()
                        .for_each(|(column, (heap, values))| {
                            let target = j + column;
                            for (row, &value) in values.iter().enumerate() {
                                let gene = start + row;
                                if gene < target {
                                    offer_defined(
                                        heap,
                                        target,
                                        Edge {
                                            target: gene,
                                            value,
                                        },
                                        k,
                                    );
                                }
                            }
                        })
                });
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

#[cfg(test)]
mod tests;
