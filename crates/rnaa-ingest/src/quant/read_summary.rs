//! Where the reads of a run went: a few numbers to judge its quality by.
use super::unique::GeneGroups;
use kallistors::pseudoalign::EcCounts;
use kallistors::quant::QuantResult;
use rnaa_storage::config::ReadSummaryDetail;
use serde::Serialize;

/// Upper ends of the classes by number of transcripts in the full summary.
const TRANSCRIPTS: [usize; 7] = [1, 2, 5, 10, 20, 50, usize::MAX];
/// Numbers of top genes whose share of the counts the full summary has.
const TOP_GENES: [usize; 4] = [1, 10, 100, 1000];

/// All numbers but the last ones count fragments: pairs, or single reads.
#[derive(Debug, Serialize)]
pub(super) struct ReadSummary {
    processed: u64,
    unmapped: u64,
    mapped: u64,
    /// Every compatible transcript belongs to the same gene.
    one_gene: u64,
    several_genes: u64,
    /// The annotation has no gene for the transcripts.
    without_gene: u64,
    one_transcript: u64,
    /// With an estimate of at least one fragment.
    transcripts_detected: usize,
    genes_detected: usize,
    /// Of pairs that map to one place.
    #[serde(skip_serializing_if = "Option::is_none")]
    fragment_length: Option<FragmentLength>,
    #[serde(flatten)]
    details: Option<Details>,
}

#[derive(Debug, Serialize)]
struct FragmentLength {
    mean: f64,
    sd: f64,
}

#[derive(Debug, Serialize)]
struct Details {
    transcripts_per_fragment: Vec<Bin>,
    /// Share of the assigned fragments, in genes ordered by their counts.
    top_genes_share: Vec<TopGenes>,
}

#[derive(Debug, Serialize)]
struct Bin {
    from: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    to: Option<usize>,
    fragments: u64,
}

#[derive(Debug, Serialize)]
struct TopGenes {
    genes: usize,
    share: f64,
}

/// Counts by class, taken before the classes go to the EM.
pub(super) struct Classes {
    detail: ReadSummaryDetail,
    processed: u64,
    mapped: u64,
    one_gene: u64,
    without_gene: u64,
    one_transcript: u64,
    by_transcripts: [u64; TRANSCRIPTS.len()],
    fragment_length: Option<FragmentLength>,
}

impl Classes {
    /// `None` if no summary is wanted.
    pub fn of(mapped: &EcCounts, genes: &GeneGroups, detail: ReadSummaryDetail) -> Option<Self> {
        if detail == ReadSummaryDetail::None {
            return None;
        }
        let mut found = Self {
            detail,
            processed: mapped.reads_processed,
            mapped: mapped.reads_aligned,
            one_gene: 0,
            without_gene: 0,
            one_transcript: 0,
            by_transcripts: [0; TRANSCRIPTS.len()],
            fragment_length: mapped.fragment_length_hist.as_deref().and_then(moments),
        };
        for (class, &count) in mapped.ec_list.iter().zip(&mapped.counts) {
            let count = u64::from(count);
            let Some((&first, rest)) = class.split_first() else {
                continue;
            };
            if count == 0 {
                continue;
            }
            let gene = genes.gene_of(first);
            if rest.iter().all(|&other| genes.gene_of(other) == gene) {
                if gene.is_some() {
                    found.one_gene += count;
                } else {
                    found.without_gene += count;
                }
            }
            if rest.is_empty() {
                found.one_transcript += count;
            }
            let bin = TRANSCRIPTS.partition_point(|&end| end < class.len());
            found.by_transcripts[bin] += count;
        }
        Some(found)
    }

    pub fn finish(self, result: &QuantResult, genes: &GeneGroups) -> ReadSummary {
        let mut by_gene = vec![0.0; genes.len()];
        for (transcript, count) in result.est_counts.iter().enumerate() {
            if let Some(gene) = genes.gene_of(transcript as u32) {
                by_gene[gene] += count;
            }
        }
        let detected = |counts: &[f64]| counts.iter().filter(|&&count| count >= 1.0).count();
        let genes_detected = detected(&by_gene);
        let details = (self.detail == ReadSummaryDetail::Full).then(|| {
            let mut from = 1;
            let bins = TRANSCRIPTS.iter().zip(self.by_transcripts);
            let transcripts_per_fragment = bins
                .map(|(&end, fragments)| {
                    let bin = Bin {
                        from,
                        to: (end < usize::MAX).then_some(end),
                        fragments,
                    };
                    from = end.saturating_add(1);
                    bin
                })
                .collect();
            by_gene.sort_unstable_by(|a, b| b.total_cmp(a));
            let total: f64 = by_gene.iter().sum();
            let top_genes_share = TOP_GENES
                .into_iter()
                .filter(|&count| count < by_gene.len() && total > 0.0)
                .map(|genes| TopGenes {
                    genes,
                    share: by_gene[..genes].iter().sum::<f64>() / total,
                })
                .collect();
            Details {
                transcripts_per_fragment,
                top_genes_share,
            }
        });
        ReadSummary {
            processed: self.processed,
            unmapped: self.processed.saturating_sub(self.mapped),
            mapped: self.mapped,
            one_gene: self.one_gene,
            several_genes: self
                .mapped
                .saturating_sub(self.one_gene + self.without_gene),
            without_gene: self.without_gene,
            one_transcript: self.one_transcript,
            transcripts_detected: detected(&result.est_counts),
            genes_detected,
            fragment_length: self.fragment_length,
            details,
        }
    }
}

/// Mean and standard deviation of a histogram of lengths.
fn moments(histogram: &[u32]) -> Option<FragmentLength> {
    let total: f64 = histogram.iter().map(|&count| f64::from(count)).sum();
    if total == 0.0 {
        return None;
    }
    let sum = |value: &dyn Fn(f64) -> f64| -> f64 {
        let lengths = histogram.iter().enumerate();
        lengths
            .map(|(length, &count)| value(length as f64) * f64::from(count))
            .sum()
    };
    let mean = sum(&|length| length) / total;
    let variance = sum(&|length| (length - mean).powi(2)) / total;
    let rounded = |value: f64| (value * 10.0).round() / 10.0;
    Some(FragmentLength {
        mean: rounded(mean),
        sd: rounded(variance.sqrt()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lengths_have_a_mean_and_a_deviation() {
        assert!(moments(&[0; 5]).is_none());
        let mut histogram = vec![0; 301];
        histogram[100] = 1;
        histogram[300] = 1;
        let found = moments(&histogram).unwrap();
        assert_eq!((found.mean, found.sd), (200.0, 100.0));
    }
}
