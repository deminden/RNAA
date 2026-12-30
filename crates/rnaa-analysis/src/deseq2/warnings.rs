//! Signs that the statistics of a finished fit can be wrong.
//!
//! The rsdeseq2 command line prints these checks; its library leaves them to
//! the caller. RNAA records them with the result, so that a reused result and
//! a report repeat them.
use rsdeseq2::{core::DeseqFit, diagnostics::unscaled_covariates, prelude::DesignMatrix};
use serde::{Deserialize, Serialize};

use crate::design::DesignContract;
use anyhow::Result;

/// Genes named per warning. The message always gives the full count.
const MAX_GENES: usize = 1000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WarningKind {
    UnscaledCovariates,
    NotConverged,
    OvershotDispersions,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FitWarning {
    pub kind: WarningKind,
    pub message: String,
    /// Affected genes, at most the first 1,000.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub genes: Vec<String>,
}

/// Advice for a design that the units of its numeric covariates spoil. Such a
/// fit can fail outright, so this is also part of the error.
pub(super) fn unscaled_design(contract: &DesignContract) -> Result<Option<String>> {
    let design = DesignMatrix::from_row_major(
        contract.samples.len(),
        contract.coefficient_names.len(),
        contract.matrix.clone(),
        None,
    )?;
    Ok(unscaled_covariates(&design).map(|found| {
        let names = found
            .columns
            .iter()
            .map(|&column| contract.coefficient_names[column].as_str())
            .collect::<Vec<_>>()
            .join(", ");
        format!(
            "the units of the numeric covariates make this design badly conditioned (condition \
             number {:.0}, or {:.0} with scaled covariates), so statistics can be wrong. Centre \
             and scale {names}, for example with `scale(name)` in the design. This does not \
             change what the other coefficients mean",
            found.condition_number, found.standardized_condition_number,
        )
    }))
}

/// Check the design and the final per-gene fits.
pub fn assess(
    fit: &DeseqFit,
    contract: &DesignContract,
    gene_names: Option<&[String]>,
) -> Result<Vec<FitWarning>> {
    let named = |kind, rows: &[usize], message| FitWarning {
        kind,
        message,
        genes: gene_names
            .map(|names| {
                rows.iter()
                    .take(MAX_GENES)
                    .map(|&row| names[row].clone())
                    .collect()
            })
            .unwrap_or_default(),
    };
    let mut warnings = Vec::new();
    if let Some(message) = unscaled_design(contract)? {
        warnings.push(named(WarningKind::UnscaledCovariates, &[], message));
    }
    let failed = [&fit.beta_converged, &fit.reduced_beta_converged]
        .into_iter()
        .flatten();
    let mut rows = failed
        .flat_map(|converged| converged.iter().enumerate())
        .filter(|&(row, &converged)| !converged && !fit.all_zero[row])
        .map(|(row, _)| row)
        .collect::<Vec<_>>();
    rows.sort_unstable();
    rows.dedup();
    if !rows.is_empty() {
        let tested = fit.all_zero.iter().filter(|&&zero| !zero).count();
        warnings.push(named(
            WarningKind::NotConverged,
            &rows,
            format!(
                "{} of {tested} genes did not converge, so their statistics can be wrong. \
                 Scaling numeric covariates often helps",
                rows.len(),
            ),
        ));
    }
    let rows = fit.overshot_dispersion_rows().unwrap_or_default();
    if !rows.is_empty() {
        warnings.push(named(
            WarningKind::OvershotDispersions,
            &rows,
            format!(
                "the dispersion search of {} genes stopped at its lower bound, as DESeq2's does. \
                 Their standard errors are too small, so treat their p-values with care",
                rows.len(),
            ),
        ));
    }
    Ok(warnings)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        deseq2::fitting::{Outliers, fit_formula},
        design::{DesignFit, PreparedDesign},
        metadata::{ColumnSpec, ColumnType, MetadataConfig},
    };
    use rnaa_runtime::Fence;
    use rsdeseq2::{matrix::CountMatrix, prelude::DeseqBuilder};

    #[test]
    fn raw_units_are_reported_and_scaling_clears_the_warning() -> Result<()> {
        const SAMPLES: usize = 12;
        const GENES: usize = 100;
        let rows = (0..SAMPLES)
            .map(|i| {
                vec![
                    if i % 2 == 0 { "A" } else { "B" }.to_owned(),
                    format!("{}", 400 + (i * 137) % 900),
                ]
            })
            .collect::<Vec<_>>();
        let ids = (0..SAMPLES).map(|i| format!("S{i}")).collect::<Vec<_>>();
        let mut schema = MetadataConfig::default();
        schema
            .columns
            .insert("minutes".into(), ColumnSpec::new(ColumnType::Numeric));
        let counts = (0..GENES * SAMPLES)
            .map(|cell| {
                let (gene, sample) = (cell / SAMPLES, cell % SAMPLES);
                (100 + 3 * gene + (gene * 31 + sample * 17 + gene * sample * 7) % 23 * 5) as u32
            })
            .collect::<Vec<_>>();
        let counts = CountMatrix::from_row_major_u32(GENES, SAMPLES, counts)?;
        let kinds = |formula: &str| -> Result<Vec<FitWarning>> {
            let contract = PreparedDesign::prepare(
                &["condition".into(), "minutes".into()],
                &rows,
                &ids,
                formula,
                &schema,
                DesignFit::DifferentialExpression(&[]),
                &Fence::never(),
            )?
            .contract;
            let builder = DeseqBuilder::new()
                .try_model_frame(contract.model_frame_checked(&Fence::never())?)?;
            Ok(fit_formula(&builder, &counts, &contract, None, Outliers::Replace)?.warnings)
        };
        let raw = kinds("~ minutes + condition")?;
        assert_eq!(raw[0].kind, WarningKind::UnscaledCovariates);
        assert!(raw[0].message.contains("Centre and scale minutes"));
        for formula in ["~ scale(minutes) + condition", "~ condition"] {
            assert!(
                kinds(formula)?
                    .iter()
                    .all(|warning| warning.kind != WarningKind::UnscaledCovariates),
                "{formula}"
            );
        }
        Ok(())
    }
}
