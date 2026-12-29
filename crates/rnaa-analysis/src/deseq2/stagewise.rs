//! Adjusted p-values of transcripts within the genes that were selected first.
//!
//! Selecting genes and then transcripts within them is a choice of its own, which
//! two separate adjustments do not cover. Heller et al. (2009) keep the expected
//! share of selected genes with any wrong result below `alpha`: the transcripts of
//! each selected gene are tested at `alpha` times the share of selected genes.
//! Van den Berge et al. (2017), <https://doi.org/10.1186/s13059-017-1277-0>, apply it
//! to transcripts.

/// The first stage.
pub struct Screening<'a> {
    /// Adjusted p-value of each gene; nothing for genes that were not tested.
    pub genes: &'a [Option<f64>],
    pub alpha: f64,
    /// Transcripts that must differ if their gene does. Holm's method then has fewer
    /// hypotheses to guard against.
    pub implied: usize,
}

/// Adjust the p-values of transcripts whose genes passed. A value of at most
/// `screening.alpha` is a selected transcript; other limits have no meaning. `sizes`
/// has the number of hypotheses of each gene, if some have no p-value.
pub fn adjust(
    screening: &Screening<'_>,
    genes: &[Option<usize>],
    pvalues: &[Option<f64>],
    sizes: Option<&[usize]>,
) -> Vec<Option<f64>> {
    let mut adjusted = vec![None; pvalues.len()];
    let tested = screening.genes.iter().flatten().count();
    let passes = |padj: &&f64| **padj <= screening.alpha;
    let passed = screening.genes.iter().flatten().filter(passes).count();
    if passed == 0 {
        return adjusted;
    }
    let fewer = tested as f64 / passed as f64;
    let mut members = vec![Vec::new(); screening.genes.len()];
    for (row, (gene, pvalue)) in genes.iter().zip(pvalues).enumerate() {
        if let (Some(gene), Some(pvalue)) = (*gene, *pvalue) {
            members[gene].push((pvalue, row));
        }
    }
    for (gene, mut members) in members.into_iter().enumerate() {
        let Some(screened) = screening.genes[gene].filter(|padj| passes(&padj)) else {
            continue;
        };
        members.sort_by(|a, b| a.0.total_cmp(&b.0));
        let size = sizes.map_or(0, |sizes| sizes[gene]).max(members.len());
        // No transcript is more certain than its gene.
        let mut highest = screened;
        for (rank, (pvalue, row)) in members.into_iter().enumerate() {
            let left = (size - rank).min(size.saturating_sub(screening.implied));
            highest = highest.max((pvalue * left as f64 * fewer).min(1.0));
            adjusted[row] = Some(highest);
        }
    }
    adjusted
}

#[cfg(test)]
mod tests {
    use super::*;

    #[track_caller]
    fn close(found: &[Option<f64>], expected: &[Option<f64>]) {
        assert_eq!(found.len(), expected.len());
        for (a, b) in found.iter().zip(expected) {
            match (a, b) {
                (Some(a), Some(b)) => assert!((a - b).abs() < 1e-12, "{found:?}"),
                _ => assert_eq!(a, b, "{found:?}"),
            }
        }
    }

    #[test]
    fn only_genes_that_pass_have_results_and_pay_for_the_selection() {
        // Two of four tested genes pass, so each p-value counts twice.
        let screening = Screening {
            genes: &[Some(0.01), Some(0.3), None, Some(0.04), Some(0.9)],
            alpha: 0.05,
            implied: 0,
        };
        let genes = [Some(0), Some(0), Some(0), Some(1), Some(2), Some(3), None];
        let pvalues = [0.02, 0.004, 0.012, 1e-9, 1e-9, 1e-9, 1e-9].map(Some);
        close(
            &adjust(&screening, &genes, &pvalues, None),
            &[
                // Holm: 3 * 0.004, 2 * 0.012, 1 * 0.02, twice.
                Some(0.048),
                Some(0.024),
                Some(0.048),
                None,
                None,
                // Not below the value of its gene.
                Some(0.04),
                None,
            ],
        );
    }

    #[test]
    fn hypotheses_that_the_first_stage_settles_are_not_counted() {
        let screening = Screening {
            genes: &[Some(0.01), Some(0.02)],
            alpha: 0.05,
            implied: 2,
        };
        let genes = [Some(0), Some(0), Some(0), Some(0), Some(1), Some(1)];
        let pvalues = [0.01, 0.012, 0.03, 0.2, 0.5, 0.5].map(Some);
        close(
            &adjust(&screening, &genes, &pvalues, None),
            // Four transcripts count as 2, 2, 2 and 1; a pair changes together.
            &[0.02, 0.024, 0.06, 0.2, 0.02, 0.02].map(Some),
        );
        // A transcript without a p-value may be one of the two that differ.
        let sizes = [5, 2];
        close(
            &adjust(&screening, &genes, &pvalues, Some(&sizes))[..2],
            &[Some(0.03), Some(0.036)],
        );
    }

    #[test]
    fn nothing_is_selected_without_a_gene() {
        let screening = Screening {
            genes: &[Some(0.2), None],
            alpha: 0.1,
            implied: 0,
        };
        let found = adjust(
            &screening,
            &[Some(0), Some(1)],
            &[Some(0.0), Some(0.0)],
            None,
        );
        assert_eq!(found, [None, None]);
    }
}
