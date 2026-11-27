//! Over-representation of pathways among module members.
//!
//! For module `M` and pathway `P` within the nonconstant gene universe `U`
//! (`N = |U|`, `K = |P|`, `n = |M|`, `k = |M ∩ P|`), the p-value is the upper
//! hypergeometric tail `P(X >= k)`, as R's `phyper(k - 1, K, N - K, n,
//! lower.tail = FALSE)`. Benjamini–Hochberg runs over every module-by-pathway
//! test; pairs with no overlap have p = 1 and are counted but not written.
use anyhow::Result;
use rnaa_runtime::Fence;
use statrs::function::gamma::ln_gamma;
use std::collections::HashMap;

fn ln_choose(n: u64, k: u64) -> f64 {
    ln_gamma(n as f64 + 1.0) - ln_gamma(k as f64 + 1.0) - ln_gamma((n - k) as f64 + 1.0)
}

/// `P(X >= k)` for `X ~ Hypergeometric(N, K, n)`.
fn upper_tail(k: u64, n: u64, big_k: u64, big_n: u64) -> f64 {
    debug_assert!(big_k <= big_n && n <= big_n);
    let lowest = n.saturating_sub(big_n - big_k);
    let highest = n.min(big_k);
    if k <= lowest {
        return 1.0;
    }
    if k > highest {
        return 0.0;
    }
    let mode = ((n + 1) as f64 * (big_k + 1) as f64 / (big_n + 2) as f64).floor() as u64;
    let other = (big_n - big_k) as f64;
    if k > mode {
        // Above the mode terms decrease: sum upwards relative to the first,
        // with t(x + 1) / t(x) = (K - x)(n - x) / ((x + 1)(N - K - n + x + 1)).
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for x in k..highest {
            let x = x as f64;
            term *=
                (big_k as f64 - x) * (n as f64 - x) / ((x + 1.0) * (other - n as f64 + x + 1.0));
            sum += term;
            if term < sum * 1e-17 {
                break;
            }
        }
        let first = ln_choose(big_k, k) + ln_choose(big_n - big_k, n - k) - ln_choose(big_n, n);
        (first.exp() * sum).min(1.0)
    } else {
        // At or below the mode, 1 - P(X <= k - 1), summing downwards where
        // terms decrease: t(x - 1) / t(x) = x (N - K - n + x) / ((K - x + 1)(n - x + 1)).
        let start = k - 1;
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for x in (lowest + 1..=start).rev() {
            let x = x as f64;
            term *= x * (other - n as f64 + x) / ((big_k as f64 - x + 1.0) * (n as f64 - x + 1.0));
            sum += term;
            if term < sum * 1e-17 {
                break;
            }
        }
        let first =
            ln_choose(big_k, start) + ln_choose(big_n - big_k, n - start) - ln_choose(big_n, n);
        (1.0 - first.exp() * sum).clamp(0.0, 1.0)
    }
}

/// Benjamini–Hochberg values for `p`, as part of `tests` tests in total; the
/// tests not listed have p = 1. Undefined p-values stay undefined and are not
/// counted.
pub fn benjamini_hochberg(p: &[f64], tests: usize) -> Vec<f64> {
    let mut order: Vec<usize> = (0..p.len()).filter(|&i| !p[i].is_nan()).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let tests = tests.max(order.len()) as f64;
    let mut q = vec![f64::NAN; p.len()];
    let mut best = 1.0_f64;
    for (position, &index) in order.iter().enumerate().rev() {
        best = best.min(p[index] * tests / (position + 1) as f64);
        q[index] = best;
    }
    q
}

/// One module-by-pathway test with at least one shared gene.
pub struct Hit {
    pub module: u32,
    pub pathway: u32,
    pub overlap: u32,
    pub p_value: f64,
}

/// Pathway membership by gene, built once per run.
pub struct Index<'a> {
    by_gene: HashMap<&'a str, Vec<u32>>,
    sizes: Vec<u64>,
    universe: u64,
}

impl<'a> Index<'a> {
    pub fn new(
        pathways: &'a [rsfgsea::prelude::Pathway],
        universe: usize,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let mut by_gene: HashMap<&str, Vec<u32>> = HashMap::new();
        for (index, pathway) in pathways.iter().enumerate() {
            for gene in &pathway.genes {
                fence.check()?;
                by_gene.entry(gene.as_str()).or_default().push(index as u32);
            }
        }
        Ok(Self {
            by_gene,
            sizes: pathways
                .iter()
                .map(|pathway| pathway.genes.len() as u64)
                .collect(),
            universe: universe as u64,
        })
    }

    /// Tests for one module, in pathway order, omitting zero overlaps.
    pub fn module<'g>(
        &self,
        module: u32,
        members: impl IntoIterator<Item = &'g str>,
        size: usize,
        fence: &Fence<'_>,
    ) -> Result<Vec<Hit>> {
        let mut overlap = vec![0_u32; self.sizes.len()];
        for gene in members {
            fence.check()?;
            for &pathway in self.by_gene.get(gene).into_iter().flatten() {
                overlap[pathway as usize] += 1;
            }
        }
        overlap
            .iter()
            .enumerate()
            .filter(|(_, count)| **count > 0)
            .map(|(pathway, &count)| {
                fence.check()?;
                Ok(Hit {
                    module,
                    pathway: pathway as u32,
                    overlap: count,
                    p_value: upper_tail(
                        count as u64,
                        size as u64,
                        self.sizes[pathway],
                        self.universe,
                    ),
                })
            })
            .collect()
    }

    pub fn size(&self, pathway: u32) -> u64 {
        self.sizes[pathway as usize]
    }

    pub fn expected(&self, pathway: u32, size: usize) -> f64 {
        self.sizes[pathway as usize] as f64 * size as f64 / self.universe as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn choose(n: u64, k: u64) -> u128 {
        (0..k).fold(1_u128, |acc, i| acc * (n - i) as u128 / (i + 1) as u128)
    }

    #[test]
    fn upper_tail_matches_exact_rational_sums() {
        for (big_n, big_k, n) in [
            (60_u64, 12_u64, 9_u64),
            (40, 30, 25),
            (50, 1, 10),
            (30, 15, 15),
        ] {
            let total = choose(big_n, n) as f64;
            let lowest = n.saturating_sub(big_n - big_k);
            for k in 0..=n.min(big_k) + 1 {
                let exact = (k.max(lowest)..=n.min(big_k))
                    .map(|x| choose(big_k, x) * choose(big_n - big_k, n - x))
                    .sum::<u128>() as f64
                    / total;
                let observed = upper_tail(k, n, big_k, big_n);
                assert!(
                    (observed - exact).abs() <= 1e-12 * exact.max(1e-300),
                    "N={big_n} K={big_k} n={n} k={k}: {observed} vs {exact}"
                );
            }
        }
        // Very small tails keep relative precision: all of a 10-gene module in
        // a 10-gene pathway out of 20,000 genes.
        let p = upper_tail(10, 10, 10, 20_000);
        let exact = (0..10)
            .map(|i| (10 - i) as f64 / (20_000 - i) as f64)
            .product::<f64>();
        assert!((p / exact - 1.0).abs() < 1e-9, "{p} vs {exact}");
    }

    #[test]
    fn bh_matches_p_adjust_and_counts_untested_pairs() {
        // R: p.adjust(c(0.01, 0.04, 0.03, 0.2), "BH") = 0.04 0.0533 0.0533 0.2
        let q = benjamini_hochberg(&[0.01, 0.04, 0.03, 0.2], 4);
        let expected = [0.04, 0.04 * 4.0 / 3.0, 0.04 * 4.0 / 3.0, 0.2];
        for (a, b) in q.iter().zip(expected) {
            assert!((a - b).abs() < 1e-15, "{a} vs {b}");
        }
        // Two further tests with p = 1: p.adjust(c(0.01, 0.04, 1, 1), "BH").
        let q = benjamini_hochberg(&[0.01, 0.04], 4);
        assert!((q[0] - 0.04).abs() < 1e-15 && (q[1] - 0.08).abs() < 1e-15);
        let q = benjamini_hochberg(&[f64::NAN, 0.5], 1);
        assert!(q[0].is_nan() && q[1] == 0.5);
    }

    #[test]
    fn module_hits_count_overlaps_and_skip_disjoint_pathways() {
        let pathway = |name: &str, genes: &[&str]| rsfgsea::prelude::Pathway {
            name: name.into(),
            description: None,
            genes: genes.iter().map(|gene| gene.to_string()).collect(),
        };
        let pathways = [
            pathway("P1", &["a", "b", "c"]),
            pathway("P2", &["x", "y"]),
            pathway("P3", &["c", "d"]),
        ];
        let index = Index::new(&pathways, 10, &Fence::never()).unwrap();
        let hits = index
            .module(0, ["a", "c", "e"], 3, &Fence::never())
            .unwrap();
        let summary: Vec<_> = hits.iter().map(|hit| (hit.pathway, hit.overlap)).collect();
        assert_eq!(summary, [(0, 2), (2, 1)]);
        assert_eq!(hits[0].p_value, upper_tail(2, 3, 3, 10));
        assert!((index.expected(0, 3) - 0.9).abs() < 1e-15);
    }
}
