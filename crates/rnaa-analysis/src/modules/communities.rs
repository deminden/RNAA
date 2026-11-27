//! Opt-in module detection: deterministic Louvain community detection over
//! the shared-nearest-neighbour (SNN) graph of the module neighbour lists.
//!
//! The SNN weight of a pair is the Jaccard index of the two genes'
//! neighbourhoods (each including the gene itself). Louvain is run without
//! randomness: nodes are visited in index order, a node moves only to a
//! strictly better community (ties go to the lowest community label), and
//! communities are relabelled by their first member at every level. The
//! result therefore depends only on the graph and the resolution.
use anyhow::Result;
use rnaa_runtime::Fence;

/// Weighted undirected graph as sorted adjacency lists. A self-loop, if any,
/// appears once in its node's list and carries the full internal weight.
pub(super) type Graph = Vec<Vec<(usize, f64)>>;

/// SNN graph over the union of the neighbour lists.
pub(super) fn snn_graph(neighbors: &[Vec<usize>], fence: &Fence<'_>) -> Result<Graph> {
    let n = neighbors.len();
    let sets = neighbors
        .iter()
        .enumerate()
        .map(|(gene, list)| {
            fence.check()?;
            let mut set = list.clone();
            set.push(gene);
            set.sort_unstable();
            set.dedup();
            Ok(set)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut graph: Graph = vec![Vec::new(); n];
    for (gene, list) in neighbors.iter().enumerate() {
        fence.check()?;
        for &other in list {
            if other == gene {
                continue;
            }
            let shared = intersection(&sets[gene], &sets[other]);
            let weight = shared as f64 / (sets[gene].len() + sets[other].len() - shared) as f64;
            graph[gene].push((other, weight));
            graph[other].push((gene, weight));
        }
    }
    for list in &mut graph {
        fence.check()?;
        list.sort_unstable_by_key(|entry| entry.0);
        // A pair found from both ends has the same weight; keep it once.
        list.dedup_by(|a, b| a.0 == b.0);
    }
    Ok(graph)
}

fn intersection(a: &[usize], b: &[usize]) -> usize {
    let (mut i, mut j, mut count) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                count += 1;
                i += 1;
                j += 1;
            }
        }
    }
    count
}

/// Community label of every node (labels `0..` in order of first member).
pub(super) fn louvain(graph: &Graph, resolution: f64, fence: &Fence<'_>) -> Result<Vec<usize>> {
    let mut membership = (0..graph.len()).collect::<Vec<_>>();
    let mut level = graph.clone();
    loop {
        fence.poll()?;
        let (labels, moved) = local_moving(&level, resolution, fence)?;
        let count = labels.iter().max().map_or(0, |max| max + 1);
        for label in &mut membership {
            fence.check()?;
            *label = labels[*label];
        }
        if !moved || count == level.len() {
            return Ok(membership);
        }
        level = aggregate(&level, &labels, count, fence)?;
    }
}

/// One Louvain level: move nodes until no move improves modularity. Returns
/// compact labels (by first member) and whether any node moved.
fn local_moving(graph: &Graph, resolution: f64, fence: &Fence<'_>) -> Result<(Vec<usize>, bool)> {
    let n = graph.len();
    let degree = graph
        .iter()
        .map(|list| list.iter().map(|&(_, weight)| weight).sum::<f64>())
        .collect::<Vec<_>>();
    let total = degree.iter().sum::<f64>();
    let mut community = (0..n).collect::<Vec<_>>();
    let mut totals = degree.clone();
    if total <= 0.0 {
        return Ok((community, false));
    }
    let mut moved_any = false;
    let mut links = vec![0.0_f64; n];
    let mut touched = Vec::new();
    // Each sweep must improve modularity, so this terminates; the cap only
    // guards against floating-point cycling.
    for _ in 0..1000 {
        let mut moved = false;
        for node in 0..n {
            fence.check()?;
            let own = community[node];
            totals[own] -= degree[node];
            for &(other, weight) in &graph[node] {
                if other == node {
                    continue;
                }
                let target = community[other];
                if links[target] == 0.0 {
                    touched.push(target);
                }
                links[target] += weight;
            }
            touched.sort_unstable();
            let gain = |target: usize, links: &[f64]| {
                links[target] - resolution * totals[target] * degree[node] / total
            };
            let mut best = own;
            let mut best_gain = gain(own, &links);
            for &target in &touched {
                let candidate = gain(target, &links);
                // Strictly better only: ties keep the node where it is, and
                // among other communities the lowest label (visited first) wins.
                if candidate > best_gain {
                    best = target;
                    best_gain = candidate;
                }
            }
            for &target in &touched {
                links[target] = 0.0;
            }
            touched.clear();
            totals[best] += degree[node];
            if best != own {
                community[node] = best;
                moved = true;
                moved_any = true;
            }
        }
        if !moved {
            break;
        }
    }
    let mut relabel = vec![usize::MAX; n];
    let mut next = 0;
    for label in &mut community {
        if relabel[*label] == usize::MAX {
            relabel[*label] = next;
            next += 1;
        }
        *label = relabel[*label];
    }
    Ok((community, moved_any))
}

/// Collapse each community into one node; internal weight becomes a self-loop.
fn aggregate(graph: &Graph, labels: &[usize], count: usize, fence: &Fence<'_>) -> Result<Graph> {
    let mut merged = vec![std::collections::BTreeMap::<usize, f64>::new(); count];
    for (node, list) in graph.iter().enumerate() {
        fence.check()?;
        let from = labels[node];
        for &(other, weight) in list {
            *merged[from].entry(labels[other]).or_insert(0.0) += weight;
        }
    }
    Ok(merged
        .into_iter()
        .map(|map| map.into_iter().collect())
        .collect())
}

/// Newman modularity of `labels` at `resolution`.
#[cfg(test)]
pub(super) fn modularity(graph: &Graph, labels: &[usize], resolution: f64) -> f64 {
    let degree = graph
        .iter()
        .map(|list| list.iter().map(|&(_, weight)| weight).sum::<f64>())
        .collect::<Vec<_>>();
    let total = degree.iter().sum::<f64>();
    let count = labels.iter().max().map_or(0, |max| max + 1);
    let mut internal = vec![0.0; count];
    let mut totals = vec![0.0; count];
    for (node, list) in graph.iter().enumerate() {
        totals[labels[node]] += degree[node];
        for &(other, weight) in list {
            if labels[other] == labels[node] {
                internal[labels[node]] += weight;
            }
        }
    }
    (0..count)
        .map(|c| internal[c] / total - resolution * (totals[c] / total).powi(2))
        .sum()
}

/// Adjusted Rand index of two labellings.
#[cfg(test)]
pub(super) fn adjusted_rand_index(a: &[usize], b: &[usize]) -> f64 {
    use std::collections::HashMap;
    let pairs = |n: f64| n * (n - 1.0) / 2.0;
    let mut table = HashMap::<(usize, usize), f64>::new();
    let mut rows = HashMap::<usize, f64>::new();
    let mut cols = HashMap::<usize, f64>::new();
    for (&x, &y) in a.iter().zip(b) {
        *table.entry((x, y)).or_default() += 1.0;
        *rows.entry(x).or_default() += 1.0;
        *cols.entry(y).or_default() += 1.0;
    }
    let index = table.values().map(|&n| pairs(n)).sum::<f64>();
    let row_sum = rows.values().map(|&n| pairs(n)).sum::<f64>();
    let col_sum = cols.values().map(|&n| pairs(n)).sum::<f64>();
    let expected = row_sum * col_sum / pairs(a.len() as f64);
    let maximum = (row_sum + col_sum) / 2.0;
    (index - expected) / (maximum - expected)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> (Graph, Vec<usize>, Vec<usize>, f64) {
        let text = include_str!("louvain_fixture.tsv");
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        let reference_q = header.rsplit(' ').next().unwrap().parse::<f64>().unwrap();
        let n = lines
            .next()
            .unwrap()
            .rsplit(' ')
            .next()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let labels = |line: &str| {
            line.split(' ')
                .skip(2)
                .map(|v| v.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        };
        let planted = labels(lines.next().unwrap());
        let networkx = labels(lines.next().unwrap());
        let mut graph: Graph = vec![Vec::new(); n];
        for line in lines {
            let fields = line.split('\t').collect::<Vec<_>>();
            let (a, b) = (
                fields[0].parse::<usize>().unwrap(),
                fields[1].parse::<usize>().unwrap(),
            );
            let weight = fields[2].parse::<f64>().unwrap();
            graph[a].push((b, weight));
            graph[b].push((a, weight));
        }
        for list in &mut graph {
            list.sort_unstable_by_key(|entry| entry.0);
        }
        (graph, planted, networkx, reference_q)
    }

    #[test]
    fn agrees_with_networkx_louvain_on_a_planted_partition() {
        let (graph, planted, networkx, reference_q) = fixture();
        let labels = louvain(&graph, 1.0, &Fence::never()).unwrap();
        let q = modularity(&graph, &labels, 1.0);
        assert!(
            (modularity(&graph, &networkx, 1.0) - reference_q).abs() < 1e-9,
            "fixture modularity is reproduced by this definition"
        );
        assert!(
            q >= reference_q - 1e-3,
            "modularity {q} vs networkx {reference_q}"
        );
        assert!(adjusted_rand_index(&labels, &networkx) >= 0.95);
        assert!(adjusted_rand_index(&labels, &planted) >= 0.95);
    }

    #[test]
    fn is_deterministic_and_resolution_controls_granularity() {
        let (graph, _, _, _) = fixture();
        let once = louvain(&graph, 1.0, &Fence::never()).unwrap();
        assert_eq!(once, louvain(&graph, 1.0, &Fence::never()).unwrap());
        let count = |labels: &[usize]| labels.iter().max().unwrap() + 1;
        let coarse = louvain(&graph, 0.2, &Fence::never()).unwrap();
        let fine = louvain(&graph, 5.0, &Fence::never()).unwrap();
        assert!(count(&coarse) <= count(&once) && count(&once) <= count(&fine));
    }

    #[test]
    fn snn_weights_are_jaccard_indices_of_closed_neighbourhoods() {
        let neighbors = vec![vec![1, 2], vec![0, 2], vec![0, 1], vec![2]];
        let graph = snn_graph(&neighbors, &Fence::never()).unwrap();
        // {0,1,2} and {0,1,2}: 3/3; {0,1,2} and {2,3}: 1/4.
        assert_eq!(graph[0], vec![(1, 1.0), (2, 1.0)]);
        assert_eq!(graph[3], vec![(2, 0.25)]);
        assert_eq!(graph[2].len(), 3);
    }
}
