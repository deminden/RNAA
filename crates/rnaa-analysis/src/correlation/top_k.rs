//! Shared bounded selection of signed edges by absolute coefficient.
use anyhow::Result;
use ndarray::{ArrayView2, Axis};
use rayon::prelude::*;
use rnaa_runtime::Fence;
use std::{cmp::Ordering, collections::BinaryHeap};

#[derive(Copy, Clone)]
pub struct Edge {
    pub target: usize,
    pub value: f64,
}

pub fn offer(heap: &mut BinaryHeap<Edge>, edge: Edge, k: usize) {
    if k == 0 {
        return;
    }
    if heap.len() < k {
        heap.push(edge);
    } else if edge < *heap.peek().expect("nonempty edge heap") {
        *heap.peek_mut().expect("nonempty edge heap") = edge;
    }
}

/// Give each defined upper-triangle coefficient to both endpoint heaps.
/// The caller can filter candidates or refine a coefficient before insertion.
/// Return the number of undefined cells in the original tile.
pub fn offer_tile(
    tile: ArrayView2<'_, f64>,
    (row, column): (usize, usize),
    heaps: &mut [BinaryHeap<Edge>],
    k: usize,
    fence: &Fence<'_>,
    candidate: impl Fn(usize, Edge, &BinaryHeap<Edge>) -> Option<Edge> + Sync,
) -> Result<u64> {
    let mut undefined = 0;
    for (view, start, offset, order) in [
        (tile.view(), row, column, Ordering::Greater),
        (tile.t(), column, row, Ordering::Less),
    ] {
        let count_undefined = order == Ordering::Greater;
        undefined += heaps[start..start + view.nrows()]
            .par_iter_mut()
            .zip(view.axis_iter(Axis(0)).into_par_iter())
            .enumerate()
            .map(|(index, (heap, values))| {
                fence.check()?;
                let gene = start + index;
                let mut count = 0;
                for (column, &value) in values.iter().enumerate() {
                    if !value.is_finite() {
                        count += u64::from(count_undefined);
                        continue;
                    }
                    let target = offset + column;
                    if target.cmp(&gene) == order
                        && let Some(edge) = candidate(gene, Edge { target, value }, heap)
                    {
                        offer(heap, edge, k);
                    }
                }
                Ok::<_, anyhow::Error>(count)
            })
            .try_reduce(|| 0, |left, right| Ok(left + right))?;
    }
    Ok(undefined)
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

/// Wide tiles amortise scheduling while keeping the configured row count.
pub fn column_width(block_rows: usize, genes: usize) -> usize {
    block_rows
        .saturating_mul(16)
        .clamp(1, 4096)
        .min(genes.max(1))
}
