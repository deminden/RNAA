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

#[allow(clippy::too_many_arguments)]
pub(super) fn write(
    path: &Path,
    genes: &[String],
    prepared: &Prepared,
    mode: &OutputMode,
    block_rows: usize,
    output_budget: u64,
    pool: &rayon::ThreadPool,
    check: &impl Fn() -> Result<()>,
) -> Result<Statistics> {
    let _phase = rnaa_runtime::metrics::phase("corr.tiles");
    check()?;
    let mut writer = Sink::create(path, genes, mode, output_budget, check)?;
    let mut statistics = Statistics::default();
    let mut tiles = 0usize;
    let k = match mode {
        OutputMode::TopK { k } => (*k).min(genes.len() - 1),
        _ => 0,
    };
    for start in (0..genes.len()).step_by(block_rows) {
        check()?;
        let end = (start + block_rows).min(genes.len());
        let mut heaps = (start..end)
            .map(|_| BinaryHeap::<Edge>::new())
            .collect::<Vec<_>>();
        let mut stripes = vec![Vec::<Edge>::new(); end - start];
        let first_column = if matches!(mode, OutputMode::Threshold { .. }) {
            start
        } else {
            0
        };
        for j in (first_column..genes.len()).step_by(block_rows) {
            if tiles.is_multiple_of(16) {
                check()?;
            }
            let column_end = (j + block_rows).min(genes.len());
            let block = pool.install(|| prepared.block(start..end, j..column_end));
            tiles += 1;
            statistics.peak_block_entries = statistics.peak_block_entries.max(block.len());
            for ((row, column), &value) in block.indexed_iter() {
                let (gene, target) = (start + row, j + column);
                statistics.evaluated_entries += 1;
                if !value.is_finite() {
                    statistics.undefined_entries += 1;
                }
                let edge = Edge { target, value };
                match mode {
                    OutputMode::Dense => stripes[row].push(edge),
                    OutputMode::Threshold { min_abs_r }
                        if target > gene && value.is_finite() && value.abs() >= *min_abs_r =>
                    {
                        stripes[row].push(edge)
                    }
                    OutputMode::TopK { .. } if target != gene && value.is_finite() && k > 0 => {
                        let heap = &mut heaps[row];
                        offer(heap, edge, k);
                    }
                    _ => {}
                }
            }
        }
        statistics.peak_retained_edges = statistics
            .peak_retained_edges
            .max(heaps.iter().map(BinaryHeap::len).sum());
        statistics.peak_stripe_entries = statistics
            .peak_stripe_entries
            .max(stripes.iter().map(Vec::len).sum());
        for (row, (heap, mut stripe)) in heaps.into_iter().zip(stripes).enumerate() {
            let gene = &genes[start + row];
            if matches!(mode, OutputMode::TopK { .. }) {
                stripe = heap.into_vec();
                stripe.sort();
            }
            writer.row(gene, &stripe, genes, check)?;
        }
    }
    check()?;
    writer.finish(genes, check)?;
    Ok(statistics)
}

#[cfg(test)]
mod tests;
