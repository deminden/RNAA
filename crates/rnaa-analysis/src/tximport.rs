//! Numerical transcript-to-gene import over decoded abundance rows.
use anyhow::{Context, Result, anyhow, bail};
use serde::{Deserialize, Serialize};
use std::str::FromStr;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(try_from = "String")]
pub enum CountMode {
    #[serde(rename = "no")]
    No,
    #[serde(rename = "scaledTPM")]
    #[value(name = "scaledTPM")]
    ScaledTpm,
    #[default]
    #[serde(rename = "lengthScaledTPM")]
    #[value(name = "lengthScaledTPM")]
    LengthScaledTpm,
    /// Sums of the estimated counts, without any correction for length. For reads
    /// that mark one end of a transcript.
    #[serde(rename = "raw")]
    #[value(name = "raw")]
    Raw,
}

impl CountMode {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::No => "no",
            Self::ScaledTpm => "scaledTPM",
            Self::LengthScaledTpm => "lengthScaledTPM",
            Self::Raw => "raw",
        }
    }
}

impl FromStr for CountMode {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        if value.eq_ignore_ascii_case("dtuScaledTPM") {
            bail!(
                "dtuScaledTPM requires transcript-level output; use no, scaledTPM, lengthScaledTPM or raw for gene-level DE"
            );
        }
        clap::ValueEnum::from_str(value, true)
            .map_err(|_| anyhow!("unsupported counts_from_abundance mode '{value}'"))
    }
}

impl TryFrom<String> for CountMode {
    type Error = anyhow::Error;

    fn try_from(value: String) -> Result<Self> {
        value.parse()
    }
}

/// Gene counts, offsets, and diagnostics from transcript import.
#[derive(Debug, Clone)]
pub struct ImportedCounts {
    pub gene_ids: Vec<String>,
    pub sample_ids: Vec<String>,
    /// Gene-major, sample-minor integer matrix matching rsdeseq2 CountMatrix.
    pub counts: Vec<u32>,
    /// Optional tximport-style gene/sample length normalization factors.
    pub normalization_factors: Option<Vec<f64>>,
    pub diagnostics: Vec<ImportDiagnostics>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ImportDiagnostics {
    pub sample_id: String,
    pub mapped_transcripts: usize,
    pub unmapped_transcripts: usize,
    pub mapped_count_fraction: f64,
}

/// Per-gene sums of one sample, in gene order.
struct SampleSums {
    counts: Vec<f64>,
    tpm: Vec<f64>,
    /// TPM-weighted effective length, `NaN` where the gene has no TPM.
    lengths: Vec<f64>,
    library_size: f64,
}

/// Transcript position, estimated counts, TPM, and effective length.
pub type AbundanceRow = (Option<usize>, f64, f64, f64);

/// Accumulate decoded samples in input order. Only one sample's transcript
/// rows are needed at a time. Gene IDs and transcript positions are supplied
/// by the caller after mapping and validating the inputs.
pub struct GeneImport {
    genes: Vec<String>,
    gene_of: Vec<Option<usize>>,
    fallback: Vec<(f64, usize)>,
    sample_sums: Vec<SampleSums>,
    diagnostics: Vec<ImportDiagnostics>,
}

impl GeneImport {
    pub fn new(genes: Vec<String>, gene_of: Vec<Option<usize>>, samples: usize) -> Result<Self> {
        if gene_of.iter().flatten().any(|&gene| gene >= genes.len()) {
            bail!("transcript mapping contains an out-of-range gene index");
        }
        genes
            .len()
            .checked_mul(samples)
            .context("gene count matrix exceeds addressable size")?;
        Ok(Self {
            fallback: vec![(0.0, 0); genes.len()],
            genes,
            gene_of,
            sample_sums: Vec::with_capacity(samples),
            diagnostics: Vec::with_capacity(samples),
        })
    }

    pub fn push_sample(&mut self, sample_id: &str, rows: Vec<AbundanceRow>) -> Result<()> {
        let (sums, diagnostic) = sum_sample(
            &self.gene_of,
            self.genes.len(),
            sample_id,
            rows,
            &mut self.fallback,
        )?;
        self.sample_sums.push(sums);
        self.diagnostics.push(diagnostic);
        Ok(())
    }

    pub fn finish(self, mode: CountMode) -> Result<ImportedCounts> {
        let Self {
            genes,
            sample_sums,
            fallback,
            diagnostics,
            ..
        } = self;
        if diagnostics.len() < 2 {
            bail!("need at least two quantified samples for differential expression");
        }
        genes
            .len()
            .checked_mul(diagnostics.len())
            .context("gene count matrix exceeds addressable size")?;
        let (mut normalization_factors, average_lengths) =
            impute_lengths(&genes, &sample_sums, &fallback, mode == CountMode::No)?;
        let counts = gene_counts(mode, &genes, &sample_sums, &average_lengths)?;
        if let Some(lengths) = &mut normalization_factors {
            normalize_lengths(lengths, diagnostics.len());
        }
        Ok(ImportedCounts {
            gene_ids: genes,
            sample_ids: diagnostics
                .iter()
                .map(|diagnostic| diagnostic.sample_id.clone())
                .collect(),
            counts,
            normalization_factors,
            diagnostics,
        })
    }
}

/// Sums one sample's transcripts to genes and converts the TPM-weighted
/// length sums into weighted mean lengths.
fn sum_sample(
    gene_of: &[Option<usize>],
    n_genes: usize,
    sample_id: &str,
    rows: Vec<AbundanceRow>,
    fallback: &mut [(f64, usize)],
) -> Result<(SampleSums, ImportDiagnostics)> {
    let mut sums = SampleSums {
        counts: vec![0.0; n_genes],
        tpm: vec![0.0; n_genes],
        lengths: vec![0.0; n_genes],
        library_size: 0.0,
    };
    let mut all_counts = 0.0;
    let (mut mapped, mut unmapped) = (0, 0);
    for (position, est_counts, tpm, eff_length) in rows {
        all_counts += est_counts;
        let gene = match position {
            Some(position) => *gene_of
                .get(position)
                .context("transcript index is outside the mapping")?,
            None => None,
        };
        let Some(gene) = gene else {
            unmapped += 1;
            continue;
        };
        mapped += 1;
        fallback[gene].0 += eff_length;
        fallback[gene].1 += 1;
        sums.counts[gene] += est_counts;
        sums.tpm[gene] += tpm;
        // Weighted length accumulates in `lengths` until converted below.
        sums.lengths[gene] += tpm * eff_length;
        sums.library_size += est_counts;
    }
    if mapped == 0 {
        bail!("no abundance transcripts mapped to genes for sample '{sample_id}'");
    }
    if !all_counts.is_finite() || !sums.library_size.is_finite() {
        bail!("abundance totals overflowed for sample '{sample_id}'");
    }
    let diagnostic = ImportDiagnostics {
        sample_id: sample_id.to_owned(),
        mapped_transcripts: mapped,
        unmapped_transcripts: unmapped,
        mapped_count_fraction: if all_counts > 0.0 {
            sums.library_size / all_counts
        } else {
            1.0
        },
    };
    for gene in 0..n_genes {
        let tpm = sums.tpm[gene];
        sums.lengths[gene] = if tpm > 0.0 {
            sums.lengths[gene] / tpm
        } else {
            f64::NAN
        };
    }
    Ok((sums, diagnostic))
}

/// Imputes absent weighted lengths as tximport does: geometric mean of
/// expressed samples, or the unweighted transcript/sample mean if all zero.
/// Keeps gene-major lengths only when the caller needs per-sample offsets.
fn impute_lengths(
    gene_ids: &[String],
    per_sample: &[SampleSums],
    fallback: &[(f64, usize)],
    keep_lengths: bool,
) -> Result<(Option<Vec<f64>>, Vec<f64>)> {
    let n_samples = per_sample.len();
    let mut raw_lengths = keep_lengths.then(|| Vec::with_capacity(gene_ids.len() * n_samples));
    let mut average_lengths = vec![0.0; gene_ids.len()];
    let mut observed = Vec::with_capacity(n_samples);
    for (gene_idx, (gene, average)) in gene_ids.iter().zip(&mut average_lengths).enumerate() {
        observed.clear();
        observed.extend(
            per_sample
                .iter()
                .map(|sums| sums.lengths[gene_idx])
                .filter(|v| v.is_finite() && *v > 0.0),
        );
        let replacement = if observed.is_empty() {
            let (sum, count) = fallback[gene_idx];
            sum / count as f64
        } else {
            (observed.iter().map(|v| v.ln()).sum::<f64>() / observed.len() as f64).exp()
        };
        for sums in per_sample {
            let length = sums.lengths[gene_idx];
            let length = if length.is_finite() {
                length
            } else {
                replacement
            };
            if !length.is_finite() || length <= 0.0 {
                bail!("invalid aggregated effective length for '{gene}'");
            }
            if let Some(lengths) = &mut raw_lengths {
                lengths.push(length);
            }
            *average += length / n_samples as f64;
        }
    }
    Ok((raw_lengths, average_lengths))
}

/// Rounds gene-level counts for the selected `countsFromAbundance` mode.
fn gene_counts(
    mode: CountMode,
    gene_ids: &[String],
    per_sample: &[SampleSums],
    average_lengths: &[f64],
) -> Result<Vec<u32>> {
    let n_genes = gene_ids.len();
    let n_samples = per_sample.len();
    let scale = |gene_idx: usize| {
        if mode == CountMode::LengthScaledTpm {
            average_lengths[gene_idx]
        } else {
            1.0
        }
    };
    let mut counts = vec![0_u32; n_genes * n_samples];
    for (sample_idx, sums) in per_sample.iter().enumerate() {
        let scaled_sum = (0..n_genes)
            .map(|gene_idx| sums.tpm[gene_idx] * scale(gene_idx))
            .sum::<f64>();
        if !scaled_sum.is_finite() {
            bail!("scaled abundance totals overflowed");
        }
        for (gene_idx, gene) in gene_ids.iter().enumerate() {
            let value = if matches!(mode, CountMode::No | CountMode::Raw) {
                sums.counts[gene_idx]
            } else if scaled_sum > 0.0 {
                sums.tpm[gene_idx] * scale(gene_idx) * sums.library_size / scaled_sum
            } else {
                0.0
            };
            if !value.is_finite() || value < 0.0 || value > u32::MAX as f64 {
                bail!("gene count is outside rsdeseq2's supported u32 range for '{gene}'");
            }
            // R's round() uses ties-to-even, including after transcript aggregation.
            counts[gene_idx * n_samples + sample_idx] = value.round_ties_even() as u32;
        }
    }
    Ok(counts)
}

fn normalize_lengths(lengths: &mut [f64], n_samples: usize) {
    for row in lengths.chunks_exact_mut(n_samples) {
        let geometric_mean = (row
            .iter()
            .filter(|v| **v > 0.0)
            .map(|v| v.ln())
            .sum::<f64>()
            / row.iter().filter(|v| **v > 0.0).count().max(1) as f64)
            .exp();
        for length in row {
            *length /= geometric_mean;
        }
    }
}

/// Complete DESeq2-style offsets: median ratios on length-corrected counts,
/// followed by row geometric centering of the product. Never round corrected counts.
pub fn complete_length_offsets(
    counts: &[u32],
    factors: &mut [f64],
    n_samples: usize,
) -> Result<Vec<f64>> {
    if n_samples == 0
        || counts.len() != factors.len()
        || !counts.len().is_multiple_of(n_samples)
        || factors.iter().any(|v| !v.is_finite() || *v <= 0.0)
    {
        bail!("invalid count/length normalization matrix");
    }
    let mut ratios = vec![Vec::new(); n_samples];
    for (row, lengths) in counts.chunks(n_samples).zip(factors.chunks(n_samples)) {
        if row.contains(&0) {
            continue;
        }
        let logs = row
            .iter()
            .zip(lengths)
            .map(|(count, length)| (*count as f64 / length).ln())
            .collect::<Vec<_>>();
        let mean = logs.iter().sum::<f64>() / n_samples as f64;
        for (sample, log) in logs.iter().enumerate() {
            ratios[sample].push(log - mean);
        }
    }
    let mut size_factors = Vec::new();
    for mut values in ratios {
        if values.is_empty() {
            bail!(
                "cannot estimate ratio size factors: every gene contains a zero; supply a less sparse cohort"
            );
        }
        values.sort_by(f64::total_cmp);
        let middle = values.len() / 2;
        let median = if values.len().is_multiple_of(2) {
            (values[middle - 1] + values[middle]) / 2.0
        } else {
            values[middle]
        };
        size_factors.push(median.exp());
    }
    let center = (size_factors.iter().map(|v| v.ln()).sum::<f64>() / n_samples as f64).exp();
    for value in &mut size_factors {
        *value /= center;
    }
    for row in factors.chunks_mut(n_samples) {
        for (value, sf) in row.iter_mut().zip(&size_factors) {
            *value *= sf;
        }
        let center = (row.iter().map(|v| v.ln()).sum::<f64>() / n_samples as f64).exp();
        for value in row {
            *value /= center;
        }
    }
    Ok(size_factors)
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn unrounded_gene_counts_conserve_mapped_transcript_mass(
            transcripts in prop::collection::vec((prop::option::of(0_usize..7), 0_u16..8000), 1..120),
            unknown_count in 0_u16..8000,
        ) {
            let mapping: Vec<_> = transcripts.iter().map(|(gene, _)| *gene).collect();
            prop_assume!(mapping.iter().any(Option::is_some));
            // Eighths are exactly representable. A direct integer sum over the
            // generated mapped transcripts is independent of gene aggregation.
            let expected: u32 = transcripts
                .iter()
                .filter(|(gene, _)| gene.is_some())
                .map(|(_, count)| u32::from(*count))
                .sum();
            let rows = transcripts
                .into_iter()
                .enumerate()
                .map(|(position, (_, count))| {
                    let count = f64::from(count) / 8.0;
                    (Some(position), count, count, 200.0)
                })
                .chain([(None, f64::from(unknown_count) / 8.0, 0.0, 200.0)])
                .collect();
            let mut import =
                GeneImport::new((0..7).map(|i| format!("g{i}")).collect(), mapping, 1).unwrap();
            import.push_sample("sample", rows).unwrap();
            prop_assert_eq!(
                import.sample_sums[0].counts.iter().sum::<f64>(),
                f64::from(expected) / 8.0,
            );
        }

        #[test]
        fn completed_offsets_have_unit_geometric_mean(
            (samples, cells) in (2_usize..=8, 2_usize..=32).prop_flat_map(|(samples, genes)| {
                let counts = prop_oneof![1 => Just(0_u32), 3 => 1_u32..=10_000];
                (Just(samples), prop::collection::vec((counts, 1_u16..=16_384), samples * genes))
            }),
        ) {
            let (mut counts, mut factors): (Vec<_>, Vec<_>) = cells
                .into_iter()
                .map(|(count, length)| (count, f64::from(length)))
                .unzip();
            // Keep one complete gene so the size-factor estimator has a ratio
            // for each sample, even when the generated cohort is sparse.
            for count in &mut counts[..samples] {
                *count += 1;
            }
            let sizes = complete_length_offsets(&counts, &mut factors, samples).unwrap();
            for row in std::iter::once(sizes.as_slice()).chain(factors.chunks_exact(samples)) {
                prop_assert!(row.iter().all(|value| value.is_finite() && *value > 0.0));
                let geometric_mean = row.iter().product::<f64>().powf(1.0 / samples as f64);
                prop_assert!((geometric_mean - 1.0).abs() < 1e-12, "{geometric_mean}");
            }
        }
    }

    #[test]
    fn offsets_estimate_library_sizes_after_length_correction() {
        let mut factors = vec![0.5, 2.0, 0.5, 2.0];
        let sizes = complete_length_offsets(&[100, 400, 200, 800], &mut factors, 2).unwrap();
        for value in sizes {
            assert!((value - 1.0).abs() < 1e-12);
        }
        for (actual, expected) in factors.iter().zip([0.5, 2.0, 0.5, 2.0]) {
            assert!((actual - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn offset_estimation_rejects_sparse_or_invalid_matrices() {
        assert!(complete_length_offsets(&[0, 1, 1, 0], &mut [1.0; 4], 2).is_err());
        assert!(complete_length_offsets(&[1, 1], &mut [0.0, 1.0], 2).is_err());
        assert!(complete_length_offsets(&[1], &mut [1.0], 2).is_err());
    }
}
