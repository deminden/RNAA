//! Apply DESeq2 results() policies after constructing each explicit contrast.
use super::{LfcAlternative, LfcShrinkage, WaldThreshold};
use crate::metadata::FrozenColumn;
use anyhow::{Context, Result};
use rsdeseq2::{
    core::DeseqFit,
    independent_filtering::{IndependentFilteringOptions, apply_independent_filtering},
    matrix::CountMatrix,
    results::{
        DeseqResults, apply_cooks_cutoff, apply_cooks_cutoff_with_low_count_heuristic,
        default_cooks_cutoff,
    },
};
use serde::Serialize;

pub fn wald_options(threshold: Option<WaldThreshold>) -> rsdeseq2::glm::wald::WaldTestOptions {
    use rsdeseq2::glm::wald::{WaldAlternative, WaldTestOptions};
    let options = WaldTestOptions::default();
    let Some(threshold) = threshold else {
        return options;
    };
    let alternative = match threshold.alternative {
        LfcAlternative::GreaterAbs => WaldAlternative::GreaterAbs,
        LfcAlternative::LessAbs => WaldAlternative::LessAbs,
        LfcAlternative::Greater => WaldAlternative::Greater,
        LfcAlternative::Less => WaldAlternative::Less,
    };
    options.with_lfc_threshold(threshold.log2_fold_change, alternative)
}

#[derive(Serialize)]
pub struct ResultPolicy {
    cooks_cutoff: Option<f64>,
    low_count_heuristic: bool,
    cooks_outliers: usize,
    independent_filter_alpha: f64,
    filter_theta: Option<f64>,
    filter_threshold: Option<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub shrinkage_warnings: Vec<String>,
}

pub fn finalize(
    results: &mut DeseqResults,
    fit: &DeseqFit,
    counts: &CountMatrix,
    contract: &crate::design::DesignContract,
    alpha: f64,
    new_all_zero_rows: &[usize],
) -> Result<ResultPolicy> {
    let cutoff = default_cooks_cutoff(counts.n_samples(), contract.rank)?;
    // DESeq2's special rescue applies only to a formula with one two-level factor.
    let low_count_heuristic = contract.metadata.columns.len() == 1
        && contract.metadata.columns.values().all(
            |column| matches!(column, FrozenColumn::Factor { levels, .. } if levels.len() == 2),
        );
    if low_count_heuristic {
        apply_cooks_cutoff_with_low_count_heuristic(
            results,
            cutoff,
            counts,
            fit.cooks
                .as_ref()
                .context("fit is missing Cook's distances")?,
        )?;
    } else {
        apply_cooks_cutoff(results, cutoff)?;
    }
    for &index in new_all_zero_rows {
        let row = &mut results.rows[index];
        row.log2_fold_change = Some(0.0);
        row.lfc_se = Some(0.0);
        row.stat = Some(0.0);
        row.pvalue = Some(1.0);
        row.cooks_outlier = Some(false);
    }
    let options = IndependentFilteringOptions {
        alpha,
        ..Default::default()
    };
    let filtering = apply_independent_filtering(results, &options)?;
    Ok(ResultPolicy {
        cooks_cutoff: cutoff,
        low_count_heuristic,
        cooks_outliers: results
            .rows
            .iter()
            .filter(|row| row.cooks_outlier == Some(true))
            .count(),
        independent_filter_alpha: options.alpha,
        filter_theta: filtering.filter_theta,
        filter_threshold: filtering.filter_threshold,
        shrinkage_warnings: Vec::new(),
    })
}

pub fn shrink(
    results: &mut DeseqResults,
    method: LfcShrinkage,
    admit: impl FnOnce(u64) -> Result<()>,
) -> Result<Vec<String>> {
    use rsdeseq2::shrinkage::{
        LocationShrinkageOptions, prepare_mixture_grid, shrink_location_batch,
    };

    let LfcShrinkage::Ashr = method;
    let na = f64::from_bits(0x7ff0_0000_0000_07a2);
    let (effect, se): (Vec<_>, Vec<_>) = results
        .rows
        .iter()
        .map(|row| (row.log2_fold_change.unwrap_or(na), row.lfc_se.unwrap_or(na)))
        .unzip();
    let mut options = LocationShrinkageOptions::default();
    let grid = prepare_mixture_grid(&effect, &se, &options.grid)?;
    let rows = effect.len() as u128;
    let components = grid.initial_weights.len() as u128;
    // Log likelihood and optimizer matrices, square Hessian workspaces,
    // and per-row posterior summaries for one contrast at a time.
    let bytes = 16 * 1024 * 1024 + 32 * rows * components + 64 * components.pow(2) + 192 * rows;
    admit(bytes.try_into().context("ashr working memory overflow")?)?;
    options.supplied_grid = Some(grid);
    let fit = shrink_location_batch(&effect, &se, &options)?;
    for ((row, mean), sd) in results
        .rows
        .iter_mut()
        .zip(fit.posterior_mean)
        .zip(fit.posterior_sd)
    {
        row.log2_fold_change = mean.is_finite().then_some(mean);
        row.lfc_se = sd.is_finite().then_some(sd);
    }
    Ok(fit.warnings.iter().map(ToString::to_string).collect())
}
