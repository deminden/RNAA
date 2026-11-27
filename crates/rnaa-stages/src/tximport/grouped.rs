//! Pool fractional transcript counts before gene import, scaling or rounding.
use super::{ImportedCounts, import_inputs};
use anyhow::{Result, bail};
use rnaa_formats::quant_h5::QuantRow;
use rnaa_storage::{Fence, config::CountMode, error::Condition};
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

impl QuantifiedSample {
    pub fn single(sample_id: String, path: PathBuf) -> Self {
        Self {
            runs: vec![RunAbundance {
                run_id: sample_id.clone(),
                path,
            }],
            sample_id,
        }
    }
}

#[derive(Default)]
struct Pooled {
    length: f64,
    counts: f64,
    rate: f64,
    lengths: f64,
}

/// Import abundances in the supplied biological sample order.
///
/// RNAA pooled-estimates policy v1:
/// C_t = sum_r C_tr; M_t = sum_r C_tr / L_tr; L_t = C_t / M_t;
/// TPM_t = 1e6 M_t / sum_t M_t. All-zero targets use mean effective length.
/// This pools estimated transcript mass, not raw reads or bootstrap replicates.
/// Single-run samples retain their original quantifier TPM/length estimates.
pub fn import_kallisto_abundances(
    samples: &[QuantifiedSample],
    mapping: &Path,
    mode: CountMode,
    expected: Option<&[rnaa_storage::ManifestArtifact]>,
    fence: &Fence<'_>,
) -> Result<ImportedCounts> {
    if samples.len() < 2 {
        return Err(Condition::InvalidInput
            .with_message("need at least two quantified samples for differential expression"));
    }
    let mut seen_samples = BTreeSet::new();
    let mut seen_runs = BTreeSet::new();
    for sample in samples {
        if sample.sample_id.trim().is_empty()
            || !seen_samples.insert(&sample.sample_id)
            || sample.runs.is_empty()
        {
            return Err(Condition::InvalidInput.with_message(
                "biological sample IDs must be unique/nonempty and have contributing runs",
            ));
        }
        for run in &sample.runs {
            if run.run_id.trim().is_empty() || !seen_runs.insert(&run.run_id) {
                return Err(Condition::InvalidInput.with_message(
                    "each sequencing run must contribute to exactly one biological sample",
                ));
            }
        }
    }
    import_inputs(samples, mapping, mode, expected, fence)
}

pub(super) fn pool(
    sample: &QuantifiedSample,
    expected: Option<&[rnaa_storage::ManifestArtifact]>,
    fence: &Fence<'_>,
    mut visit: impl FnMut(QuantRow<f64, &str>) -> Result<()>,
) -> Result<()> {
    let mut targets = BTreeMap::<String, Pooled>::new();
    let mut ordered = sample.runs.iter().collect::<Vec<_>>();
    ordered.sort_by(|a, b| a.run_id.cmp(&b.run_id));
    for (index, run) in ordered.into_iter().enumerate() {
        let mut normalized = BTreeSet::new();
        crate::abundance::visit(&run.path, expected, fence, |row| {
            let normalized_id = rnaa_storage::util::normalize_feature_id(row.target_id);
            if normalized_id.is_empty() || !normalized.insert(normalized_id.into_owned()) {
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
            let value = if index == 0 {
                targets.entry(row.target_id.to_owned()).or_default()
            } else if let Some(value) = targets.get_mut(row.target_id) {
                value
            } else {
                bail!(
                    "transcript set differs among runs of biological sample {}",
                    sample.sample_id
                );
            };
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
        if normalized.len() != targets.len() || normalized.is_empty() {
            bail!("incomplete transcript set in run {}", run.run_id);
        }
    }
    let rate_sum = targets.values().map(|value| value.rate).sum::<f64>();
    if !rate_sum.is_finite() {
        bail!("pooled transcript mass overflowed");
    }
    for (id, value) in targets {
        fence.check()?;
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
        visit(QuantRow {
            target_id: &id,
            length: value.length,
            eff_length: effective_length,
            est_counts: value.counts,
            tpm,
        })?;
    }
    Ok(())
}

#[cfg(test)]
mod tests;
