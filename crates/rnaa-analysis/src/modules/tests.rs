use super::*;

/// The enrichment score of a set, with equal weights if its ranks are all zero.
fn enrichment_score(ranks: &[f64], set: [usize; 3]) -> f64 {
    let weights = set.map(|gene| ranks[gene]);
    let total = weights.iter().sum::<f64>();
    let weights = if total == 0.0 { [1.0; 3] } else { weights };
    let total = weights.iter().sum::<f64>();
    let misses = (ranks.len() - set.len()) as f64;
    let (mut hit, mut extreme) = (0.0, 0.0_f64);
    for (index, (gene, weight)) in set.into_iter().zip(weights).enumerate() {
        let missed = (gene - index) as f64 / misses;
        for value in [hit - missed, hit + weight / total - missed] {
            if value.abs() > extreme.abs() {
                extreme = value;
            }
        }
        hit += weight / total;
    }
    extreme
}

/// Perfectly correlated genes get very large scores, beside which all others can
/// be zero. fgsea's own C++ has no valid order for such sets, so the reference is
/// the exact p-value over all sets of three genes.
#[test]
fn rankings_with_many_zeros_give_the_exact_p_value() {
    for leading in [20, 47] {
        let ranks = (0..100)
            .map(|gene| if gene < leading { 7000.0 } else { 0.0 })
            .collect::<Vec<_>>();
        let genes = (0..100)
            .map(|gene| format!("G{gene:03}"))
            .collect::<Vec<_>>();
        let pathway = Pathway {
            name: "TOP".into(),
            description: None,
            genes: genes[..3].to_vec(),
        };
        let observed = enrichment_score(&ranks, [0, 1, 2]);
        let (mut extreme, mut positive) = (0_u32, 0_u32);
        for a in 0..98 {
            for b in a + 1..99 {
                for c in b + 1..100 {
                    let score = enrichment_score(&ranks, [a, b, c]);
                    positive += u32::from(score >= 0.0);
                    extreme += u32::from(score >= observed - 1e-12);
                }
            }
        }
        let exact = f64::from(extreme) / f64::from(positive);
        let mut logs = (1..=40)
            .map(|seed| {
                let options = EnrichmentOptions {
                    degrees_of_freedom: 6,
                    eligible_genes: 100,
                    permutations: 1000,
                    multilevel: true,
                    seed,
                    min_pathway_size: 2,
                    max_pathway_size: 99,
                };
                let result = enrich(
                    genes.clone(),
                    ranks.clone(),
                    std::slice::from_ref(&pathway),
                    &options,
                );
                result[0].p_value.ln()
            })
            .collect::<Vec<_>>();
        logs.sort_by(f64::total_cmp);
        let median = logs[logs.len() / 2].exp();
        assert!(
            (0.7..1.4).contains(&(median / exact)),
            "{leading} leading genes: median p {median}, exact {exact}"
        );
    }
}
