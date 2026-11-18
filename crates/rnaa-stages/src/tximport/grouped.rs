//! Pool fractional transcript counts before gene import, scaling or rounding.
use super::{ImportedCounts, SampleInput, import_inputs};
use anyhow::{Result, bail};
use rnaa_formats::quant_h5::QuantRow;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

#[derive(Debug, Clone)]
pub struct RunAbundance {
    pub run_id: String,
    pub path: PathBuf,
}
#[derive(Debug, Clone)]
pub struct QuantifiedSample {
    pub sample_id: String,
    pub runs: Vec<RunAbundance>,
}

#[derive(Default)]
struct Pooled {
    length: f64,
    counts: f64,
    rate: f64,
    lengths: f64,
}

/// RNAA pooled-estimates policy v1:
/// C_t = sum_r C_tr; M_t = sum_r C_tr / L_tr; L_t = C_t / M_t;
/// TPM_t = 1e6 M_t / sum_t M_t. All-zero targets use mean effective length.
/// This pools estimated transcript mass, not raw reads or bootstrap replicates.
/// Single-run samples retain their original quantifier TPM/length estimates.
pub fn import_grouped_kallisto_abundances(
    samples: &[QuantifiedSample],
    mapping: &Path,
    mode: &str,
) -> Result<ImportedCounts> {
    import_grouped_kallisto_abundances_checked(samples, mapping, mode, None, &|| Ok(()))
}

pub fn import_grouped_kallisto_abundances_checked(
    samples: &[QuantifiedSample],
    mapping: &Path,
    mode: &str,
    expected: Option<&[rnaa_core::ManifestArtifact]>,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<ImportedCounts> {
    import_grouped_kallisto_abundances_with_sources_checked(
        samples,
        mapping,
        mode,
        expected,
        &crate::abundance_source::OriginalAbundanceSources,
        check,
    )
}

pub fn import_grouped_kallisto_abundances_with_sources_checked(
    samples: &[QuantifiedSample],
    mapping: &Path,
    mode: &str,
    expected: Option<&[rnaa_core::ManifestArtifact]>,
    sources: &(impl crate::abundance_source::AbundanceSources + Sync),
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<ImportedCounts> {
    let mut seen_samples = BTreeSet::new();
    let mut seen_runs = BTreeSet::new();
    for sample in samples {
        if sample.sample_id.trim().is_empty()
            || !seen_samples.insert(&sample.sample_id)
            || sample.runs.is_empty()
        {
            bail!("biological sample IDs must be unique/nonempty and have contributing runs");
        }
        for run in &sample.runs {
            if run.run_id.trim().is_empty() || !seen_runs.insert(&run.run_id) {
                bail!("each sequencing run must contribute to exactly one biological sample");
            }
        }
    }
    let mut ordered = samples.iter().collect::<Vec<_>>();
    ordered.sort_by(|a, b| a.sample_id.cmp(&b.sample_id));
    // Technical replicates are pooled in memory; single runs stay bound to
    // their frozen witnesses.
    let pooled = ordered
        .iter()
        .map(|sample| {
            (sample.runs.len() > 1)
                .then(|| pool(sample, expected, sources, check))
                .transpose()
        })
        .collect::<Result<Vec<_>>>()?;
    let inputs = ordered
        .iter()
        .zip(&pooled)
        .map(|(sample, rows)| {
            let input = match rows {
                Some(rows) => SampleInput::Rows(rows),
                None => SampleInput::File(&sample.runs[0].path),
            };
            (sample.sample_id.clone(), input)
        })
        .collect::<Vec<_>>();
    import_inputs(&inputs, mapping, mode, expected, sources, check)
}

fn pool(
    sample: &QuantifiedSample,
    expected: Option<&[rnaa_core::ManifestArtifact]>,
    sources: &(impl crate::abundance_source::AbundanceSources + Sync),
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<Vec<QuantRow>> {
    let mut targets = BTreeMap::<String, Pooled>::new();
    let mut ordered = sample.runs.iter().collect::<Vec<_>>();
    ordered.sort_by(|a, b| a.run_id.cmp(&b.run_id));
    for (index, run) in ordered.into_iter().enumerate() {
        let mut seen = BTreeSet::new();
        let mut normalized = BTreeSet::new();
        crate::abundance::visit_with_sources(&run.path, expected, sources, check, |row| {
            let normalized_id = rnaa_core::util::normalize_feature_id(&row.target_id);
            if normalized_id.is_empty()
                || !normalized.insert(normalized_id)
                || !seen.insert(row.target_id.clone())
            {
                bail!(
                    "duplicate/empty normalized transcript in run {}",
                    run.run_id
                );
            }
            if !row.length.is_finite() || row.length <= 0.0 || !row.has_valid_abundance() {
                bail!(
                    "invalid abundance for {} in run {}",
                    row.target_id,
                    run.run_id
                );
            }
            if index > 0 && !targets.contains_key(&row.target_id) {
                bail!(
                    "transcript set differs among runs of biological sample {}",
                    sample.sample_id
                );
            }
            let value = targets.entry(row.target_id).or_default();
            if index > 0 && value.length != row.length {
                bail!(
                    "transcript lengths differ among runs of biological sample {}",
                    sample.sample_id
                );
            }
            value.length = row.length;
            value.counts += row.est_counts;
            if row.est_counts > 0.0 {
                value.rate += row.est_counts / row.eff_length;
            }
            value.lengths += row.eff_length;
            Ok(())
        })?;
        if seen.len() != targets.len() || seen.is_empty() {
            bail!("incomplete transcript set in run {}", run.run_id);
        }
    }
    let rate_sum = targets.values().map(|value| value.rate).sum::<f64>();
    if !rate_sum.is_finite() {
        bail!("pooled transcript mass overflowed");
    }
    let mut rows = Vec::with_capacity(targets.len());
    for (id, value) in targets {
        check()?;
        let effective_length = if value.rate > 0.0 {
            value.counts / value.rate
        } else if value.counts == 0.0 {
            value.lengths / sample.runs.len() as f64
        } else {
            bail!("pooled transcript mass underflowed for {id}");
        };
        let tpm = if rate_sum > 0.0 {
            value.rate / rate_sum * 1e6
        } else {
            0.0
        };
        if !value.counts.is_finite()
            || !effective_length.is_finite()
            || effective_length < 0.0
            || (effective_length == 0.0 && value.counts > 0.0)
            || !tpm.is_finite()
        {
            bail!("invalid pooled abundance for {id}");
        }
        rows.push(QuantRow {
            target_id: id,
            length: value.length,
            eff_length: effective_length,
            est_counts: value.counts,
            tpm,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests;
