//! Shared typed model construction and statistical preflight for DE/correlation.
pub mod confounding;
mod contrasts;
pub use contrasts::validate_replication_checked;
mod correlation_budget;
pub mod scientific;
use crate::{
    contrast::ContrastSpec,
    metadata::{FrozenColumn, FrozenMetadata, MetadataConfig},
};
use anyhow::{Context, Result, bail};
pub use correlation_budget::{CorrelationModelLimits, ModelExpansionEstimate};
use rnaa_runtime::{
    Fence,
    error::{Condition, tag},
};
use rsdeseq2::design::{FormulaFactorColumn, FormulaModelFrame, FormulaNumericColumn};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Purpose {
    DifferentialExpression,
    Correlation,
}

impl Purpose {
    /// Check model source and offset policy without expanding a model frame.
    pub fn validate_formula(self, formula: &str) -> Result<()> {
        CorrelationModelLimits::default().validate_source(formula)?;
        let offsets = rsdeseq2::design::formula_has_offset_terms(formula)?;
        if self == Self::Correlation && offsets {
            bail!("offset terms are not supported for linear residualization");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResolvedContrast {
    pub name: String,
    pub factor: String,
    pub source_factor: String,
    pub numerator: String,
    pub denominator: String,
    pub reference: Option<String>,
    pub sample_levels: Vec<String>,
    pub weights: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DesignContract {
    pub schema_version: u32,
    pub formula: String,
    pub purpose: Purpose,
    pub samples: Vec<String>,
    pub metadata: FrozenMetadata,
    pub coefficient_names: Vec<String>,
    pub matrix: Vec<f64>,
    pub offsets: Vec<f64>,
    pub factor_references: BTreeMap<String, String>,
    pub rank: usize,
    pub residual_degrees_of_freedom: usize,
    pub contrasts: Vec<ResolvedContrast>,
}
#[derive(Debug)]
pub struct PreparedDesign {
    pub contract: DesignContract,
    frame: FormulaModelFrame,
}

/// The options used to prepare a design for a given analysis.
pub enum DesignFit<'a> {
    DifferentialExpression(&'a [ContrastSpec]),
    Correlation(CorrelationModelLimits),
}

impl PreparedDesign {
    /// Reject an invalid LRT before reading abundance files. Use the fitting
    /// design order and rank calculation from the pinned rsdeseq2 workflow.
    pub fn validate_likelihood_ratio(&self, reduced: &str, fence: &Fence<'_>) -> Result<()> {
        use rsdeseq2::{
            design::formula_design_for_fitting_from_model_frame, prelude::DesignMatrix,
        };

        let invalid = |error| tag(anyhow::Error::new(error), Condition::InvalidInput);
        fence.poll()?;
        let reduced = formula_design_for_fitting_from_model_frame(reduced, &self.frame)
            .map_err(invalid)
            .context("invalid reduced design for likelihood-ratio test")?;
        fence.poll()?;
        let full = formula_design_for_fitting_from_model_frame(&self.contract.formula, &self.frame)
            .map_err(invalid)?;
        if !reduced.offsets.is_empty() && reduced.offsets != full.offsets {
            return Err(Condition::InvalidInput.with_message(
                "likelihood-ratio test requires the same normalization offsets in both designs",
            ));
        }
        let full = full.design.standard_design;
        let reduced = reduced.design.standard_design;
        if reduced.n_coefficients() >= full.n_coefficients() {
            return Err(Condition::InvalidInput.with_message(
                "likelihood-ratio test requires fewer coefficients in the reduced design",
            ));
        }
        full.validate_full_rank("LRT full").map_err(invalid)?;
        fence.poll()?;
        reduced.validate_full_rank("LRT reduced").map_err(invalid)?;
        let rows = full.n_samples();
        let columns = full.n_coefficients() + reduced.n_coefficients();
        let mut combined = Vec::with_capacity(rows * columns);
        for row in 0..rows {
            fence.check()?;
            combined.extend_from_slice(full.matrix().row(row)?);
            combined.extend_from_slice(reduced.matrix().row(row)?);
        }
        fence.poll()?;
        let combined = DesignMatrix::from_row_major(rows, columns, combined, None)?;
        if combined.rank()? != full.n_coefficients() {
            return Err(Condition::InvalidInput.with_message(
                "likelihood-ratio test requires the reduced design to be nested in the full design",
            ));
        }
        Ok(())
    }

    pub fn prepare(
        headers: &[String],
        rows: &[Vec<String>],
        samples: &[String],
        formula: &str,
        schema: &MetadataConfig,
        fit: DesignFit<'_>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let (purpose, contrasts) = match fit {
            DesignFit::DifferentialExpression(contrasts) => {
                (Purpose::DifferentialExpression, contrasts)
            }
            DesignFit::Correlation(_) => (Purpose::Correlation, &[][..]),
        };
        fence.poll()?;
        purpose.validate_formula(formula)?;
        if samples.len() != rows.len()
            || samples.iter().collect::<BTreeSet<_>>().len() != samples.len()
            || samples.iter().any(|id| id.trim().is_empty())
        {
            return Err(Condition::InvalidInput
                .with_message("design sample identities must be unique and match metadata rows"));
        }
        let metadata = FrozenMetadata::resolve(headers, rows, formula, schema)?;
        if let DesignFit::Correlation(limits) = fit {
            limits.preflight(formula, &metadata, samples.len(), fence)?;
        }
        let frame = formula_frame(&metadata, samples.len(), fence)?;
        fence.poll()?;
        let expanded = rsdeseq2::design::expanded_formula_design_with_offsets_from_model_frame(
            formula, &frame,
        )
        .map_err(|error| match confounding::explain(&metadata) {
            Some(why) => Condition::InvalidInput.with_message(format!("{why} (`{formula}`)")),
            None => anyhow::Error::new(error).context("invalid typed design formula"),
        })?;
        fence.poll()?;
        let design = &expanded.design.standard_design;
        let rank = design.rank()?;
        fence.poll()?;
        if rank != design.n_coefficients() {
            let why = confounding::explain(&metadata)
                .unwrap_or_else(|| "check confounded covariates".into());
            return Err(Condition::InvalidInput.with_message(format!(
                "design matrix is rank deficient: rank {rank} for {} coefficients; {why}",
                design.n_coefficients()
            )));
        }
        if design.n_samples() <= rank {
            return Err(Condition::InvalidInput.with_message(format!(
                "design is saturated: {} biological samples for {rank} coefficients; residual degrees of freedom must be positive",
                design.n_samples()
            )));
        }
        if purpose == Purpose::DifferentialExpression && rank == 0 {
            bail!(
                "DE requires at least one model coefficient; use ~ 1 for normalization without covariates"
            );
        }
        let resolved = contrasts::resolve(
            design,
            &expanded.model_frame,
            headers,
            schema,
            contrasts,
            fence,
        )?;
        let mut factor_references = expanded
            .model_frame
            .resolved_factor_references()?
            .into_iter()
            .map(|item| (item.factor.to_string(), item.reference.to_string()))
            .collect::<BTreeMap<_, _>>();
        for contrast in &resolved {
            if let Some(reference) = &contrast.reference {
                factor_references.insert(contrast.source_factor.clone(), reference.clone());
                factor_references.insert(contrast.factor.clone(), reference.clone());
            } else {
                factor_references.remove(&contrast.source_factor);
                factor_references.remove(&contrast.factor);
            }
        }
        let contract = DesignContract {
            schema_version: 1,
            formula: formula.into(),
            purpose,
            samples: samples.to_vec(),
            metadata,
            coefficient_names: design
                .coefficient_names()
                .context("typed model coefficient names are missing")?
                .to_vec(),
            matrix: design.matrix().as_slice().to_vec(),
            offsets: expanded.offsets,
            factor_references,
            rank,
            residual_degrees_of_freedom: samples.len() - rank,
            contrasts: resolved,
        };
        Ok(Self { contract, frame })
    }
}

impl DesignContract {
    /// Reconstruct the engine's model frame from the verified typed columns.
    pub fn model_frame_checked(&self, fence: &Fence<'_>) -> Result<FormulaModelFrame> {
        formula_frame(&self.metadata, self.samples.len(), fence)
    }
}

fn formula_frame(
    metadata: &FrozenMetadata,
    samples: usize,
    fence: &Fence<'_>,
) -> Result<FormulaModelFrame> {
    let mut frame = FormulaModelFrame::default();
    for (name, column) in &metadata.columns {
        fence.check()?;
        match column {
            FrozenColumn::Numeric { values } => {
                frame.numeric_covariates.push(FormulaNumericColumn {
                    name: name.clone(),
                    values: values.clone(),
                })
            }
            FrozenColumn::Factor {
                values,
                levels,
                reference,
            } => frame.factors.push(FormulaFactorColumn {
                name: name.clone(),
                sample_levels: values.clone(),
                levels: Some(levels.clone()),
                reference: Some(reference.clone()),
            }),
        }
    }
    if frame.factors.is_empty() && frame.numeric_covariates.is_empty() {
        // The engine needs the sample dimension even for an intercept-only formula.
        frame.numeric_covariates.push(FormulaNumericColumn {
            name: "__rnaa_sample_count".into(),
            values: vec![0.0; samples],
        });
    }
    Ok(frame)
}

#[cfg(test)]
mod tests;
