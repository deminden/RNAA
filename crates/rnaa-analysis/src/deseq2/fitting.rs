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
    .map_err(fit_error)?;
    let (model, results, replacement) = match output {
        RunOutput::Results { fit, results } => (fit, results, Replacement::default()),
        RunOutput::Replacement(output) => {
            let (mut fit, results, plan) = output.into_merged_fit()?;
            let mut replacement = Replacement::default();
            if plan.requires_refit() {
                // Preserve original distances for the low-count heuristic.
                fit.max_cooks = Some(plan.post_refit_max_cooks);
                replacement = Replacement {
                    refitted_genes: plan.refit_rows.len(),
                    new_all_zero_rows: plan.new_all_zero_rows,
                };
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
    })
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
