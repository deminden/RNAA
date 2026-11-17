//! Mutual positive Spearman neighbours and full-component connectivity in tiles.
use super::super::{
    prepared::Prepared,
    stream::{Edge, offer},
};
use anyhow::Result;
use serde::Serialize;
use std::collections::BinaryHeap;

pub(super) struct Module {
    pub members: Vec<usize>,
    pub ranked: Vec<(usize, f64)>,
}
#[derive(Default, Serialize)]
pub(super) struct GraphStatistics {
    pub peak_tile_entries: usize,
    pub retained_neighbors: usize,
    pub components: usize,
    /// Genes in the largest connected component (before the size filter).
    pub largest_component: usize,
    /// Genes in components that reached the minimum module size.
    pub genes_in_modules: usize,
}

/// Mutual positive `k`-nearest-neighbour graph over Spearman correlations,
/// its connected components of at least `min_size` genes, and each member's
/// connectivity (sum of positive correlations with the other members).
///
/// Neighbours: each unordered pair is computed once and offered to both rows;
/// the heap order is total, so the retained sets do not depend on offer order.
/// Connectivity: only pairs inside a module are computed, and each gene sums
/// its module partners in ascending index order, which is the order the full
/// square used (other pairs contributed nothing).
pub(super) fn detect(
    prepared: &Prepared,
    min_size: usize,
    neighbors_k: usize,
    block_rows: usize,
    pool: &rayon::ThreadPool,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<(Vec<Module>, GraphStatistics)> {
    use ndarray::Axis;
    use rayon::prelude::*;
    let _phase = rnaa_runtime::metrics::phase("corr.modules.graph");
    let n = prepared.constant.len();
    let k = neighbors_k.min(n - 1);
    let width = super::super::stream::column_width(block_rows, n);
    let mut heaps = vec![BinaryHeap::<Edge>::new(); n];
    let mut statistics = GraphStatistics::default();
    let positive = |value: f64| value.is_finite() && value > 0.0;
    for start in (0..n).step_by(block_rows) {
        let end = (start + block_rows).min(n);
        for target in (start..n).step_by(width) {
            check()?;
            let stop = (target + width).min(n);
            let tile = pool.install(|| prepared.block(start..end, target..stop));
            statistics.peak_tile_entries = statistics.peak_tile_entries.max(tile.len());
            pool.install(|| {
                heaps[start..end]
                    .par_iter_mut()
                    .zip(tile.axis_iter(Axis(0)).into_par_iter())
                    .enumerate()
                    .for_each(|(row, (heap, values))| {
                        let gene = start + row;
                        for (column, &value) in values.iter().enumerate() {
                            let other = target + column;
                            if other > gene && positive(value) {
                                offer(
                                    heap,
                                    Edge {
                                        target: other,
                                        value,
                                    },
                                    k,
                                );
                            }
                        }
                    });
                heaps[target..stop]
                    .par_iter_mut()
                    .zip(tile.axis_iter(Axis(1)).into_par_iter())
                    .enumerate()
                    .for_each(|(column, (heap, values))| {
                        let other = target + column;
                        for (row, &value) in values.iter().enumerate() {
                            let gene = start + row;
                            if gene < other && positive(value) {
                                offer(
                                    heap,
                                    Edge {
                                        target: gene,
                                        value,
                                    },
                                    k,
                                );
                            }
                        }
                    });
            });
        }
    }
    let neighbors = heaps
        .into_iter()
        .map(|heap| {
            let mut list = heap.into_vec();
            list.sort();
            list
        })
        .collect::<Vec<_>>();
    statistics.retained_neighbors = neighbors.iter().map(Vec::len).sum();
    let mut adjacency = vec![Vec::new(); n];
    for (i, list) in neighbors.iter().enumerate() {
        check()?;
        for edge in list {
            let j = edge.target;
            if j > i && neighbors[j].iter().any(|candidate| candidate.target == i) {
                adjacency[i].push(j);
                adjacency[j].push(i);
            }
        }
    }
    let mut visited = vec![false; n];
    let mut modules = Vec::new();
    for i in 0..n {
        check()?;
        if visited[i] {
            continue;
        }
        visited[i] = true;
        let mut stack = vec![i];
        let mut members = Vec::new();
        while let Some(node) = stack.pop() {
            if members.len() % 1024 == 0 {
                check()?;
            }
            members.push(node);
            for &other in &adjacency[node] {
                if !visited[other] {
                    visited[other] = true;
                    stack.push(other);
                }
            }
        }
        statistics.largest_component = statistics.largest_component.max(members.len());
        if members.len() >= min_size {
            members.sort_unstable();
            modules.push(Module {
                members,
                ranked: vec![],
            });
        }
    }
    modules.sort_by(|a, b| {
        b.members
            .len()
            .cmp(&a.members.len())
            .then(a.members[0].cmp(&b.members[0]))
    });
    statistics.genes_in_modules = modules.iter().map(|module| module.members.len()).sum();
    for module in &mut modules {
        check()?;
        let members = &module.members;
        let connectivity = pool.install(|| {
            members
                .par_iter()
                .map(|&gene| {
                    let mut total = 0.0;
                    for &other in members {
                        if other != gene {
                            let value = prepared.value(gene, other);
                            if positive(value) {
                                total += value;
                            }
                        }
                    }
                    total
                })
                .collect::<Vec<f64>>()
        });
        module.ranked = members.iter().copied().zip(connectivity).collect();
        // Connectivity is a sum: changing which self entry is omitted can move
        // mathematical ties by a few ulps. Use an explicit reporting-order grid;
        // retain the original connectivity values in all output tables.
        module.ranked.sort_by(|a, b| {
            (b.1 * 1e10)
                .round_ties_even()
                .total_cmp(&(a.1 * 1e10).round_ties_even())
                .then(a.0.cmp(&b.0))
        });
    }
    statistics.components = modules.len();
    check()?;
    Ok((modules, statistics))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cancellation_stops_between_tiles_before_completing_the_graph() {
        let prepared = Prepared::new(
            (0..100)
                .map(|i| vec![i as f64, (i % 7) as f64, (i % 11) as f64])
                .collect(),
            rnaa_core::model::CorrelationMethod::Spearman,
        );
        let checks = std::sync::atomic::AtomicUsize::new(0);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let result = detect(&prepared, 2, 20, 7, &pool, &|| {
            if checks.fetch_add(1, std::sync::atomic::Ordering::SeqCst) + 1 == 3 {
                anyhow::bail!("cancelled graph tiles");
            }
            Ok(())
        });
        assert!(
            matches!(result, Err(error) if error.to_string().contains("cancelled graph tiles"))
        );
        assert_eq!(checks.load(std::sync::atomic::Ordering::SeqCst), 3);
    }
}
