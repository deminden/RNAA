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
    /// The counts that belong to the fit, if they were asked for and differ from the
    /// original ones.
    pub counts: Option<CountMatrix>,
}

/// What to do with outliers in groups of at least seven samples.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outliers {
    /// Fit all counts as they are.
    Keep,
    /// The default of DESeq2.
    Replace,
    /// The same, and return the counts after it. Tests that follow the fit need counts,
    /// dispersions and coefficients that belong together.
    ReplaceAndReturn,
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
    outliers: Outliers,
) -> Result<Fit> {
    let mut analysis = Analysis::formula(counts, &contract.formula).fit_type(FitType::Parametric);
    if let Some(reduced) = reduced {
        analysis = analysis.lrt_formula(reduced);
    }
    let options = match outliers {
        Outliers::Keep => None,
        _ => replacement_options(contract)?,
    };
    let output = if let Some(options) = &options {
        // RNAA applies result filtering after selecting the reported contrast.
        builder
            .clone()
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .run(&analysis.cooks_replacement(options))
    } else {
        // The engine has its own default, which is to replace.
        builder.run(&analysis.replacement(rsdeseq2::core::Replacement::Off))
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
                let replaced = plan.requires_refit() || !plan.new_all_zero_rows.is_empty();
                let wanted = replaced && outliers == Outliers::ReplaceAndReturn;
                // Replacement can leave genes with only zero counts even when
                // no other gene needs a refit.
                if plan.requires_refit() {
                    // Preserve original distances for the low-count heuristic.
                    fit.max_cooks = Some(plan.post_refit_max_cooks);
                    replacement.refitted_genes = plan.refit_rows.len();
                }
                replacement.new_all_zero_rows = plan.new_all_zero_rows;
                replacement.counts = wanted.then_some(plan.replacement.replaced_counts);
            }
            (fit, results, replacement)
        }
        other => return Err(unexpected(outliers, &other, contract)),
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

/// What to know about a fit that has another form than it was asked for.
fn unexpected(outliers: Outliers, output: &RunOutput, contract: &DesignContract) -> anyhow::Error {
    let found = match output {
        RunOutput::Fit(_) => "a fit without results",
        RunOutput::Results { .. } => "results without replacement",
        RunOutput::Replacement(_) => "results with replaced counts",
        RunOutput::BetaPrior(_) => "results with a beta prior",
        _ => "an unknown form",
    };
    anyhow::anyhow!(
        "rsdeseq2 gave {found}; outliers: {outliers:?}, samples: {}, rank of the design: {}. Please report this",
        contract.samples.len(),
        contract.rank
    )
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

    fn contract(columns: &[&str], rows: &[Vec<String>], formula: &str) -> Result<DesignContract> {
        let columns: Vec<_> = columns.iter().map(|&column| column.into()).collect();
        let ids: Vec<_> = (0..rows.len()).map(|sample| format!("S{sample}")).collect();
        Ok(PreparedDesign::prepare(
            &columns,
            rows,
            &ids,
            formula,
            &Default::default(),
            DesignFit::DifferentialExpression(&[]),
            &Fence::never(),
        )?
        .contract)
    }

    fn arms(reference: usize, test: usize) -> Vec<Vec<String>> {
        let arm = |name: &str, samples| vec![vec![name.to_owned()]; samples];
        [arm("a_ref", reference), arm("test", test)].concat()
    }

    /// Mild noise, uneven libraries, and an effect in every third row. The first row has
    /// one extreme count if `outlier` is set.
    fn noisy_counts(samples: usize, reference: usize, outlier: bool) -> Result<CountMatrix> {
        const ROWS: usize = 500;
        let mut counts: Vec<u32> = (0..samples * ROWS)
            .map(|cell| {
                let (row, sample) = (cell / samples, cell % samples);
                let noise =
                    (row * 3811 + 117 * sample + 257 * row * sample + 127 * sample * sample) % 97;
                let value = 20 + (row % 80 + 3) * (20 + noise);
                let effect = if sample >= reference && row % 3 == 0 {
                    2
                } else {
                    1
                };
                (value * effect * (3 + sample % 4) / 5) as u32
            })
            .collect();
        if outlier {
            counts[samples - 1] = 3_000_000;
        }
        Ok(CountMatrix::from_row_major_u32(ROWS, samples, counts)?)
    }

    fn builder(contract: &DesignContract) -> Result<DeseqBuilder> {
        Ok(DeseqBuilder::new().try_model_frame(contract.model_frame_checked(&Fence::never())?)?)
    }

    /// Equal to the last digit, also where there is no value.
    fn same<T: std::fmt::Debug>(left: &T, right: &T) -> bool {
        format!("{left:?}") == format!("{right:?}")
    }

    fn unreplaced(counts: &CountMatrix, contract: &DesignContract) -> Result<DeseqFit> {
        let analysis = Analysis::formula(counts, &contract.formula)
            .fit_type(FitType::Parametric)
            .replacement(rsdeseq2::core::Replacement::Off);
        match builder(contract)?.run(&analysis)? {
            RunOutput::Results { fit, .. } => Ok(fit),
            _ => panic!("replacement is off"),
        }
    }

    /// With seven samples in a group, DESeq2 replaces outliers unless it is told not to.
    #[test]
    fn a_fit_without_replacement_works_for_groups_of_any_size() -> Result<()> {
        for (reference, test) in [
            (4, 4),
            (6, 6),
            (6, 7),
            (7, 6),
            (6, 8),
            (8, 8),
            (4, 8),
            (12, 12),
        ] {
            let contract = contract(&["condition"], &arms(reference, test), "~ condition")?;
            for outlier in [false, true] {
                let counts = noisy_counts(reference + test, reference, outlier)?;
                let fit = fit_formula(
                    &builder(&contract)?,
                    &counts,
                    &contract,
                    None,
                    Outliers::Keep,
                )
                .with_context(|| format!("{reference}+{test}, outlier {outlier}"))?;
                // The very fit that the engine gives without replacement.
                assert!(
                    same(&fit.model, &unreplaced(&counts, &contract)?),
                    "{reference}+{test}"
                );
                // The fit of genes does replace the outlier, for the groups that allow it.
                let genes = fit_formula(
                    &builder(&contract)?,
                    &counts,
                    &contract,
                    None,
                    Outliers::Replace,
                )?;
                let refitted = genes.replacement.refitted_genes > 0;
                if outlier && test >= MIN_REPLACEMENT_REPLICATES {
                    assert!(refitted, "{reference}+{test}");
                }
                if reference.max(test) < MIN_REPLACEMENT_REPLICATES {
                    assert!(!refitted, "{reference}+{test}");
                }
                if !refitted {
                    assert!(
                        same(&genes.model.beta, &fit.model.beta),
                        "{reference}+{test}"
                    );
                }
            }
        }
        Ok(())
    }

    /// The first row holds the outlier. DESeq2 1.47 gives these numbers with its defaults,
    /// and with `minReplicatesForReplace = Inf`.
    #[test]
    fn groups_of_seven_agree_with_deseq2_in_r() -> Result<()> {
        for (reference, replaced, kept) in [
            (6, (0.8452718, 0.003360122), 11.2758),
            (7, (0.8152504, 0.009255055), 10.87798),
        ] {
            let contract = contract(&["condition"], &arms(reference, 7), "~ condition")?;
            let counts = noisy_counts(reference + 7, reference, true)?;
            let first = |outliers| -> Result<_> {
                let builder = builder(&contract)?;
                let fit = fit_formula(&builder, &counts, &contract, None, outliers)?;
                let tests = fit.model.wald.as_ref().context("a Wald test")?;
                let effect = fit.model.beta.as_ref().context("coefficients")?;
                let p = tests.pvalue[0].context("a value")?;
                Ok((effect.row(0).context("a row")?[1], p, fit.replacement))
            };
            let near = |left: f64, right: f64| (left / right - 1.0).abs() < 1e-6;
            let (effect, p, replacement) = first(Outliers::ReplaceAndReturn)?;
            assert!(
                near(effect, replaced.0) && near(p, replaced.1),
                "{effect} {p}"
            );
            // The counts of the fit differ in the outlier alone.
            let used = replacement.counts.context("replaced counts")?;
            let pairs = used.as_slice().iter().zip(counts.as_slice());
            let changed: Vec<_> = pairs.enumerate().filter(|(_, (a, b))| a != b).collect();
            assert_eq!(changed.len(), 1);
            assert_eq!(changed[0].0, reference + 6);
            let (effect, _, replacement) = first(Outliers::Keep)?;
            assert!(near(effect, kept), "{effect}");
            assert!(replacement.counts.is_none());
        }
        Ok(())
    }

    /// The cells of the model matrix decide, not the samples of a condition.
    #[test]
    fn blocked_and_grouped_designs_keep_their_counts_too() -> Result<()> {
        let sample = |condition: &str, batch: usize| vec![condition.into(), format!("b{batch}")];
        let blocked = |samples: usize, batches: usize| -> Vec<Vec<String>> {
            (0..samples)
                .map(|index| sample(["a_ref", "test"][index * 2 / samples], index % batches))
                .collect()
        };
        for (samples, batches, eligible) in [(16, 2, false), (28, 2, true), (16, 4, false)] {
            let contract = contract(
                &["condition", "batch"],
                &blocked(samples, batches),
                "~ batch + condition",
            )?;
            assert_eq!(
                replacement_options(&contract)?.is_some(),
                eligible,
                "{samples}"
            );
            let counts = noisy_counts(samples, samples / 2, true)?;
            let fit = fit_formula(
                &builder(&contract)?,
                &counts,
                &contract,
                None,
                Outliers::Keep,
            )?;
            assert!(same(&fit.model, &unreplaced(&counts, &contract)?));
        }
        Ok(())
    }

    #[test]
    fn an_unexpected_form_of_a_fit_is_described_without_names_of_samples() -> Result<()> {
        let contract = contract(&["condition"], &arms(7, 7), "~ condition")?;
        let counts = noisy_counts(14, 7, false)?;
        let analysis = Analysis::formula(&counts, &contract.formula);
        let output = builder(&contract)?.run(&analysis)?;
        let error = unexpected(Outliers::Keep, &output, &contract).to_string();
        for part in [
            "with replaced counts",
            "outliers: Keep",
            "samples: 14",
            "design: 2",
        ] {
            assert!(error.contains(part), "{error}");
        }
        assert!(!error.contains("S1"), "{error}");
        Ok(())
    }

    #[test]
    fn a_design_without_full_rank_is_refused_before_any_fit() {
        let rows: Vec<_> = (0..16)
            .map(|index| vec![["a", "b"][index / 8].into(), ["x", "y"][index / 8].into()])
            .collect();
        assert!(contract(&["condition", "batch"], &rows, "~ batch + condition").is_err());
    }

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
        let fit = fit_formula(&builder, &counts(5000)?, &contract, None, Outliers::Replace)?;
        assert_eq!(fit.replacement.refitted_genes, 0);
        assert_eq!(fit.replacement.new_all_zero_rows, [GENES - 1]);
        assert!(fit.model.all_zero[GENES - 1]);
        let fit = fit_formula(&builder, &counts(0)?, &contract, None, Outliers::Replace)?;
        assert!(fit.replacement.new_all_zero_rows.is_empty());
        Ok(())
    }
}
