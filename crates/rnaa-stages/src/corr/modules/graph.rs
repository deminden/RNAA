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
    community_resolution: Option<f64>,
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
    let groups = match community_resolution {
        None => components(&neighbors, check)?,
        Some(resolution) => {
            let lists = neighbors
                .iter()
                .map(|list| list.iter().map(|edge| edge.target).collect::<Vec<_>>())
                .collect::<Vec<_>>();
            let graph = super::communities::snn_graph(&lists, check)?;
            let labels = super::communities::louvain(&graph, resolution, check)?;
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

/// Connected components of the mutual neighbour graph, members ascending.
fn components(neighbors: &[Vec<Edge>], check: &impl Fn() -> Result<()>) -> Result<Vec<Vec<usize>>> {
    let n = neighbors.len();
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
    let mut groups = Vec::new();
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
        members.sort_unstable();
        groups.push(members);
    }
    Ok(groups)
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
        let result = detect(&prepared, 2, 20, None, 7, &pool, &|| {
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

    /// Four planted co-expression programmes of 40 genes plus 30 noise genes.
    fn planted(samples: usize) -> (Vec<Vec<f64>>, Vec<usize>) {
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
        for (module, programme) in programmes.iter().enumerate() {
            for _ in 0..40 {
                rows.push(
                    programme
                        .iter()
                        .map(|value| value + 0.35 * next())
                        .collect(),
                );
                truth.push(module);
            }
        }
        for _ in 0..30 {
            rows.push((0..samples).map(|_| next()).collect());
            truth.push(usize::MAX);
        }
        (rows, truth)
    }

    #[test]
    fn communities_recover_planted_modules() {
        let (rows, truth) = planted(30);
        let prepared = Prepared::new(rows, rnaa_core::model::CorrelationMethod::Spearman);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let (modules, statistics) =
            detect(&prepared, 10, 10, Some(1.0), 16, &pool, &|| Ok(())).unwrap();
        let mut found = vec![usize::MAX; truth.len()];
        for (label, module) in modules.iter().enumerate() {
            for &gene in &module.members {
                found[gene] = label;
            }
        }
        let planted_genes = (0..truth.len())
            .filter(|&gene| truth[gene] != usize::MAX)
            .collect::<Vec<_>>();
        assert!(planted_genes.iter().all(|&gene| found[gene] != usize::MAX));
        let ari = super::super::communities::adjusted_rand_index(
            &planted_genes
                .iter()
                .map(|&gene| truth[gene])
                .collect::<Vec<_>>(),
            &planted_genes
                .iter()
                .map(|&gene| found[gene])
                .collect::<Vec<_>>(),
        );
        assert!(ari >= 0.9, "adjusted Rand index {ari}");
        assert_eq!(statistics.components, modules.len());
        let again = detect(&prepared, 10, 10, Some(1.0), 7, &pool, &|| Ok(()))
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
