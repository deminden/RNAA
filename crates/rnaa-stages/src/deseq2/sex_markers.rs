use super::cohort_qc::{SexMarkerQc, SexMarkerSample};
use super::output::Annotation;
use crate::sample_plan::SamplePlan;
use anyhow::{Context, Result};
use rnaa_storage::{Fence, ReferenceBundle};
use rsdeseq2::matrix::CountMatrix;

const HUMAN: [&str; 5] = ["XIST", "RPS4Y1", "EIF1AY", "DDX3Y", "KDM5D"];
const MOUSE: [&str; 5] = ["Xist", "Kdm5d", "Eif2s3y", "Uty", "Ddx3y"];

/// Read counts for the versioned reference annotation symbols. Duplicated
/// symbols are ambiguous, so they provide no evidence for the panel.
pub(super) fn assess(
    plan: &SamplePlan,
    reference: &ReferenceBundle,
    counts: &CountMatrix,
    annotation: &Annotation,
    fence: &Fence<'_>,
) -> Result<Option<SexMarkerQc>> {
    let panel = match (
        reference.ensembl_release.as_str(),
        reference.organism.as_str(),
    ) {
        ("custom", _) => return Ok(None),
        (_, "human") => HUMAN,
        (_, "mouse") => MOUSE,
        _ => return Ok(None),
    };
    let metadata = |i: usize| {
        plan.samples[i]
            .metadata
            .get("sex")
            .map(|label| label.trim())
            .filter(|label| {
                ["f", "m", "female", "male"]
                    .iter()
                    .any(|value| label.eq_ignore_ascii_case(value))
            })
    };
    let n = counts.n_samples();
    if !(0..n).any(|i| metadata(i).is_some()) {
        return Ok(None);
    }
    let mut rows = [(None, false); 5];
    let genes = counts.gene_names().context("missing imported gene IDs")?;
    for (row, id) in genes.iter().enumerate() {
        fence.check()?;
        if let Some((symbol, _)) = annotation.get(id)
            && let Some(marker) = panel.iter().position(|name| name == symbol)
        {
            let (position, ambiguous) = &mut rows[marker];
            *ambiguous |= position.replace(row).is_some();
        }
    }
    if rows[0].0.is_none() || rows[0].1 {
        return Ok(None);
    }
    let selected = panel
        .into_iter()
        .zip(rows)
        .filter_map(|(name, (position, ambiguous))| {
            position.filter(|_| !ambiguous).map(|row| (name, row))
        })
        .collect::<Vec<_>>();
    if selected.len() < 3 {
        return Ok(None);
    }
    let mut totals = vec![0_u64; n];
    for row in counts.as_slice().chunks_exact(n) {
        fence.check()?;
        for (total, count) in totals.iter_mut().zip(row) {
            *total += u64::from(*count);
        }
    }
    let mut samples = Vec::new();
    for (i, total) in totals.into_iter().enumerate() {
        let Some(declared_sex) = metadata(i) else {
            continue;
        };
        let marker_counts = selected
            .iter()
            .map(|(_, row)| counts.as_slice()[row * n + i])
            .collect::<Vec<_>>();
        let flag = rnaa_analysis::cohort_qc::sex_marker_flag(
            declared_sex,
            marker_counts[0],
            marker_counts[1..].iter().copied(),
            total,
        );
        let sample_id = plan.samples[i].sample_id.as_str();
        if let Some(flag) = flag {
            tracing::warn!(sample = %sample_id, flag, "Cohort QC detected discordant sex marker expression");
        }
        samples.push(SexMarkerSample {
            sample_id: Some(sample_id.to_owned()),
            declared_sex: Some(declared_sex.to_owned()),
            rounded_gene_count_total: Some(total),
            marker_counts,
            flag: flag.map(str::to_owned),
        });
    }
    Ok(Some(SexMarkerQc {
        markers: selected
            .into_iter()
            .map(|(name, _)| name.to_owned())
            .collect(),
        samples: Some(samples),
    }))
}
