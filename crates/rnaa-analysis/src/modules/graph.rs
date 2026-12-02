//! Mutual positive Spearman neighbours and full-component connectivity in tiles.
use crate::correlation::{
    Prepared,
    top_k::{Edge, column_width, offer_tile},
};
use anyhow::Result;
use rayon::prelude::*;
use rnaa_runtime::Fence;
use serde::Serialize;
use std::collections::BinaryHeap;

pub struct Module {
    pub members: Vec<usize>,
    pub ranked: Vec<(usize, f64)>,
}
#[derive(Default, Serialize)]
pub struct GraphStatistics {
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
pub fn detect(
    prepared: &Prepared,
    min_size: usize,
    neighbors_k: usize,
    community_resolution: Option<f64>,
    block_rows: usize,
    pool: &rayon::ThreadPool,
    fence: &Fence<'_>,
) -> Result<(Vec<Module>, GraphStatistics)> {
    let _phase = rnaa_runtime::metrics::phase("corr.modules.graph");
    anyhow::ensure!(block_rows > 0, "module graph block size must be positive");
    let mut statistics = GraphStatistics::default();
    let neighbors = retain_neighbors(
        prepared,
        neighbors_k,
        block_rows,
        pool,
        fence,
        &mut statistics,
    )?;
    statistics.retained_neighbors = neighbors.iter().map(Vec::len).sum();
    let groups = match community_resolution {
        None => components(&neighbors, fence)?,
        Some(resolution) => {
            let graph = super::communities::snn_graph(neighbors, fence)?;
            let labels = super::communities::louvain(&graph, resolution, fence)?;
            let mut groups = vec![Vec::new(); labels.iter().max().map_or(0, |max| max + 1)];
            for (gene, &label) in labels.iter().enumerate() {
                groups[label].push(gene);
            }
            groups
        }
    };
    let mut modules = Vec::new();
    for members in groups {
        statistics.largest_component = statistics.largest_component.max(members.len());
        if members.len() >= min_size {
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
    rank_members(prepared, &mut modules, pool, fence)?;
    statistics.components = modules.len();
    fence.poll()?;
    Ok((modules, statistics))
}

fn retain_neighbors(
    prepared: &Prepared,
    neighbors_k: usize,
    block_rows: usize,
    pool: &rayon::ThreadPool,
    fence: &Fence<'_>,
    statistics: &mut GraphStatistics,
) -> Result<Vec<Vec<usize>>> {
    let n = prepared.constant_rows().len();
    let k = neighbors_k.min(n - 1);
    let width = column_width(block_rows, n);
    let mut heaps = vec![BinaryHeap::<Edge>::new(); n];

    for start in (0..n).step_by(block_rows) {
        let end = (start + block_rows).min(n);
        for target in (start..n).step_by(width) {
            fence.poll()?;
            let stop = (target + width).min(n);
            let tile = pool.install(|| prepared.block(start..end, target..stop))?;
            statistics.peak_tile_entries = statistics.peak_tile_entries.max(tile.len());
            pool.install(|| {
                offer_tile(
                    tile.view(),
                    (start, target),
                    &mut heaps,
                    k,
                    fence,
                    |_, edge, _| (edge.value > 0.0).then_some(edge),
                )
            })?;
        }
    }
    let neighbors = heaps
        .into_iter()
        .map(|heap| {
            let mut list: Vec<_> = heap.into_iter().map(|edge| edge.target).collect();
            list.sort_unstable();
            list
        })
        .collect::<Vec<_>>();
    Ok(neighbors)
}

fn rank_members(
    prepared: &Prepared,
    modules: &mut [Module],
    pool: &rayon::ThreadPool,
    fence: &Fence<'_>,
) -> Result<()> {
    for module in modules {
        fence.poll()?;
        let members = &module.members;
        let connectivity = pool.install(|| {
            members
                .par_iter()
                .map(|&gene| {
                    let mut total = 0.0;
                    for partners in members.chunks(128) {
                        fence.poll()?;
                        for &other in partners {
                            if other != gene {
                                let value = prepared.value(gene, other);
                                if positive(value) {
                                    total += value;
                                }
                            }
                        }
                    }
                    Ok(total)
                })
                .collect::<Result<Vec<f64>>>()
        })?;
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
    Ok(())
}

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

/// Connected components of the mutual neighbour graph, members ascending.
fn components(neighbors: &[Vec<usize>], fence: &Fence<'_>) -> Result<Vec<Vec<usize>>> {
    let mut visited = vec![false; neighbors.len()];
    let mut groups = Vec::new();
    for i in 0..neighbors.len() {
        fence.check()?;
        if visited[i] {
            continue;
        }
        visited[i] = true;
        let mut stack = vec![i];
        let mut members = Vec::new();
        while let Some(node) = stack.pop() {
            fence.check()?;
            members.push(node);
            for &other in &neighbors[node] {
                if !visited[other] && neighbors[other].binary_search(&node).is_ok() {
                    visited[other] = true;
                    stack.push(other);
                }
            }
        }
        members.sort_unstable();
        groups.push(members);
    }
    Ok(groups)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::correlation::CorrelationMethod;
    use rnaa_runtime::error::{Condition, condition};

    fn prepare_for_test(rows: Vec<Vec<f64>>) -> Prepared {
        Prepared::new(rows, CorrelationMethod::Spearman, &Fence::never()).unwrap()
    }

    #[test]
    fn cancellation_stops_parallel_tile_work_before_completing_the_graph() {
        let prepared = prepare_for_test(
            (0..100)
                .map(|i| vec![i as f64, (i % 7) as f64, (i % 11) as f64])
                .collect(),
        );
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let probe = || {
            if rayon::current_thread_index().is_some() {
                return Err(Condition::Cancelled.with_message("cancelled graph tiles"));
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, std::time::Duration::ZERO);
        let result = detect(&prepared, 2, 20, None, 7, &pool, &fence);
        assert_eq!(
            condition(&result.err().expect("must cancel")),
            Some(Condition::Cancelled)
        );
    }

    /// Four planted co-expression programmes of 40 genes plus 30 noise genes.
    fn planted(samples: usize) -> (Vec<Vec<f64>>, Vec<Vec<usize>>) {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1_u64 << 53) as f64 - 0.5
        };
        let programmes = (0..4)
            .map(|_| (0..samples).map(|_| next()).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let (mut rows, mut truth) = (Vec::new(), Vec::new());
        for programme in &programmes {
            let first_gene = rows.len();
            for _ in 0..40 {
                rows.push(
                    programme
                        .iter()
                        .map(|value| value + 0.35 * next())
                        .collect(),
                );
            }
            truth.push((first_gene..rows.len()).collect());
        }
        for _ in 0..30 {
            rows.push((0..samples).map(|_| next()).collect());
        }
        (rows, truth)
    }

    #[test]
    fn communities_recover_planted_modules() {
        let (rows, truth) = planted(30);
        let prepared = prepare_for_test(rows);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let (modules, statistics) =
            detect(&prepared, 10, 10, Some(1.0), 16, &pool, &Fence::never()).unwrap();
        let planted_count: usize = truth.iter().map(Vec::len).sum();
        let mut found: Vec<_> = modules
            .iter()
            .map(|module| {
                module
                    .members
                    .iter()
                    .copied()
                    .filter(|&gene| gene < planted_count)
                    .collect::<Vec<_>>()
            })
            .filter(|members| !members.is_empty())
            .collect();
        found.sort_unstable();
        assert_eq!(found, truth);
        assert_eq!(statistics.components, modules.len());
        let again = detect(&prepared, 10, 10, Some(1.0), 7, &pool, &Fence::never())
            .unwrap()
            .0;
        assert_eq!(
            modules
                .iter()
                .map(|m| m.members.clone())
                .collect::<Vec<_>>(),
            again.iter().map(|m| m.members.clone()).collect::<Vec<_>>(),
            "tile size does not change communities"
        );
    }
}
