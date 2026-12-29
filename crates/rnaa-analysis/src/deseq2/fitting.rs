//! Fit DESeq2 models and capture the engine's selected trend and replacement diagnostics.
use anyhow::{Context, Result};
use rnaa_runtime::error::{Condition, tag};
use rsdeseq2::{
    cooks::{CooksReplacementOptions, samples_for_cooks},
    core::{DeseqFit, RunOutput},
    errors::{DeseqError, ErrorKind},
    matrix::CountMatrix,
    options::FitType,
    prelude::{Analysis, DeseqBuilder, DesignMatrix},
    results::{DeseqResults, default_cooks_cutoff},
};
use serde::Serialize;

use super::warnings::{self, FitWarning};
use crate::design::DesignContract;

const MIN_REPLACEMENT_REPLICATES: usize = 7;

#[derive(Serialize)]
pub struct DispersionFit {
    requested: &'static str,
    selected: &'static str,
    fallback_reason: Option<String>,
}

pub struct Fit {
    pub model: DeseqFit,
    pub dispersion: DispersionFit,
    pub default_lrt: Option<DeseqResults>,
    pub replacement: Replacement,
    pub warnings: Vec<FitWarning>,
}

#[derive(Default)]
pub struct Replacement {
    pub refitted_genes: usize,
    pub new_all_zero_rows: Vec<usize>,
}

fn fit_error(error: DeseqError) -> anyhow::Error {
    if error.kind() == ErrorKind::Dispersion {
        tag(error.into(), Condition::InvalidInput)
    } else {
        error.into()
    }
}

pub fn fit_formula(
    builder: &DeseqBuilder,
    counts: &CountMatrix,
    contract: &DesignContract,
    reduced: Option<&str>,
) -> Result<Fit> {
    let mut analysis = Analysis::formula(counts, &contract.formula).fit_type(FitType::Parametric);
    if let Some(reduced) = reduced {
        analysis = analysis.lrt_formula(reduced);
    }
    let options = replacement_options(contract)?;
    let output = if let Some(options) = &options {
        // RNAA applies result filtering after selecting the reported contrast.
        builder
            .clone()
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .run(&analysis.cooks_replacement(options))
    } else {
        builder.run(&analysis)
    }
    .map_err(fit_error)
    .map_err(|error| match warnings::unscaled_design(contract) {
        Ok(Some(advice)) => error.context(advice),
        _ => error,
    })?;
    let (model, results, replacement) = match output {
        RunOutput::Results { fit, results } => (fit, results, Replacement::default()),
        RunOutput::Replacement(output) => {
            let (mut fit, results, plan) = output.into_merged_fit()?;
            let mut replacement = Replacement::default();
            if plan.has_replaceable_samples() {
                // Replacement can leave genes with only zero counts even when
                // no other gene needs a refit.
                if plan.requires_refit() {
                    // Preserve original distances for the low-count heuristic.
                    fit.max_cooks = Some(plan.post_refit_max_cooks);
                    replacement.refitted_genes = plan.refit_rows.len();
                }
                replacement.new_all_zero_rows = plan.new_all_zero_rows;
            }
            (fit, results, replacement)
        }
        _ => anyhow::bail!("rsdeseq2 returned an incomplete or unexpected fit"),
    };
    let selected = model
        .dispersion_trend
        .as_ref()
        .context("rsdeseq2 did not record a dispersion trend")?
        .fit_type_label();
    let warnings = warnings::assess(&model, contract, counts.gene_names())?;
    Ok(Fit {
        model,
        dispersion: DispersionFit {
            requested: "parametric",
            selected,
            fallback_reason: (selected == "local")
                .then(|| "rsdeseq2 fell back from the parametric trend to a local trend".into()),
        },
        default_lrt: reduced.map(|_| results),
        replacement,
        warnings,
    })
}

/// Fit counts that keep their outliers. Usage tests need counts, dispersions and
/// coefficients that belong together; Cook's cutoff still applies to the results.
pub fn fit_without_replacement(
    builder: &DeseqBuilder,
    counts: &CountMatrix,
    contract: &DesignContract,
) -> Result<DeseqFit> {
    let analysis = Analysis::formula(counts, &contract.formula).fit_type(FitType::Parametric);
    match builder.run(&analysis).map_err(fit_error)? {
        RunOutput::Results { fit, .. } => Ok(fit),
        _ => anyhow::bail!("rsdeseq2 returned an incomplete or unexpected fit"),
    }
}

fn replacement_options(contract: &DesignContract) -> Result<Option<CooksReplacementOptions>> {
    if contract.samples.len() < MIN_REPLACEMENT_REPLICATES {
        return Ok(None);
    }
    let design = DesignMatrix::from_row_major(
        contract.samples.len(),
        contract.coefficient_names.len(),
        contract.matrix.clone(),
        None,
    )?;
    if !samples_for_cooks(&design, MIN_REPLACEMENT_REPLICATES)?
        .into_iter()
        .any(|eligible| eligible)
    {
        return Ok(None);
    }
    Ok(default_cooks_cutoff(contract.samples.len(), contract.rank)?
        .map(CooksReplacementOptions::new))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::{DesignFit, PreparedDesign};
    use rnaa_runtime::Fence;

    #[test]
    fn a_gene_zeroed_by_replacement_is_recorded_without_a_refit() -> Result<()> {
        const SAMPLES: usize = 16;
        const GENES: usize = 200;
        let rows = (0..SAMPLES)
            .map(|i| vec![if i < SAMPLES / 2 { "A" } else { "B" }.to_owned()])
            .collect::<Vec<_>>();
        let ids = (0..SAMPLES).map(|i| format!("S{i}")).collect::<Vec<_>>();
        let contract = PreparedDesign::prepare(
            &["condition".into()],
            &rows,
            &ids,
            "~ condition",
            &Default::default(),
            DesignFit::DifferentialExpression(&[]),
            &Fence::never(),
        )?
        .contract;
        // Ordinary genes vary mildly, so none of them has an outlier. The
        // last gene has one count, which replacement turns into zero.
        let counts = |last: u32| {
            let mut counts = (0..(GENES - 1) * SAMPLES)
                .map(|cell| {
                    let (gene, sample) = (cell / SAMPLES, cell % SAMPLES);
                    let noise = (gene * 31 + sample * 17 + gene * sample * 7) % 23;
                    (100 + 3 * gene + noise * (4 + gene % 5)) as u32
                })
                .collect::<Vec<_>>();
            counts.extend([0; SAMPLES]);
            counts[(GENES - 1) * SAMPLES + 3] = last;
            CountMatrix::from_row_major_u32(GENES, SAMPLES, counts)
        };
        let builder =
            DeseqBuilder::new().try_model_frame(contract.model_frame_checked(&Fence::never())?)?;
        let fit = fit_formula(&builder, &counts(5000)?, &contract, None)?;
        assert_eq!(fit.replacement.refitted_genes, 0);
        assert_eq!(fit.replacement.new_all_zero_rows, [GENES - 1]);
        assert!(fit.model.all_zero[GENES - 1]);
        let fit = fit_formula(&builder, &counts(0)?, &contract, None)?;
        assert!(fit.replacement.new_all_zero_rows.is_empty());
        Ok(())
    }
}
