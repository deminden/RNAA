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
pub fn offer_tile(
    tile: ArrayView2<'_, f64>,
    (row, column): (usize, usize),
    heaps: &mut [BinaryHeap<Edge>],
    k: usize,
    fence: &Fence<'_>,
    candidate: impl Fn(usize, Edge, &BinaryHeap<Edge>) -> Option<Edge> + Sync,
) -> Result<()> {
    for (view, start, offset, order) in [
        (tile.view(), row, column, Ordering::Greater),
        (tile.t(), column, row, Ordering::Less),
    ] {
        heaps[start..start + view.nrows()]
            .par_iter_mut()
            .zip(view.axis_iter(Axis(0)).into_par_iter())
            .enumerate()
            .try_for_each(|(index, (heap, values))| {
                fence.check()?;
                let gene = start + index;
                for (column, &value) in values.iter().enumerate() {
                    let target = offset + column;
                    if target.cmp(&gene) == order
                        && value.is_finite()
                        && let Some(edge) = candidate(gene, Edge { target, value }, heap)
                    {
                        offer(heap, edge, k);
                    }
                }
                Ok::<_, anyhow::Error>(())
            })?;
    }
    Ok(())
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
