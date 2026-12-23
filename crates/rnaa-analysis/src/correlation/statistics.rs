//! Statistical inference for correlation coefficients.
use crate::{design::DesignContract, residual::decompose_design};
use anyhow::{Result, bail};

/// Degrees of freedom of the correlation t statistic for `samples` columns.
///
/// Without adjustment this is `n - 2`. After residualisation the correlation
/// of residuals is a partial correlation: Pearson re-centres each row, so the
/// constant is always part of the removed space, and the degrees of freedom
/// are `n - 1 - rank([1, X])` (equal to `n - 2 - q` for an intercept model
/// with `q` further independent columns).
pub fn degrees_of_freedom(samples: usize, design: Option<&DesignContract>) -> Result<usize> {
    let removed = match design {
        None => 1,
        Some(design) => {
            let columns = design.coefficient_names.len();
            if design.samples.len() != samples || design.matrix.len() != samples * columns {
                bail!("adjustment design does not match the correlation matrix samples");
            }
            let mut augmented = nalgebra::DMatrix::from_element(samples, columns + 1, 1.0);
            for row in 0..samples {
                for column in 0..columns {
                    augmented[(row, column + 1)] = design.matrix[row * columns + column];
                }
            }
            decompose_design(augmented, false).1
        }
    };
    // Zero leaves p-values undefined (written as NaN) rather than failing a
    // correlation that is otherwise allowed, such as two samples.
    Ok(samples.saturating_sub(removed + 1))
}

/// Two-sided p-value of `r` under H0: rho = 0 with `df` degrees of freedom
/// (NaN when `df` is zero or `r` is undefined).
pub fn p_value(r: f64, df: usize) -> f64 {
    EdgePValue::new(df).evaluate(r)
}

/// Prepared degrees of freedom for evaluating multiple pair probabilities.
#[derive(Clone, Copy)]
pub struct EdgePValue(Option<crate::portable::beta::PortableBeta>);

impl EdgePValue {
    pub fn new(df: usize) -> Self {
        Self((df > 0).then(|| {
            crate::portable::beta::PortableBeta::new(df as f64 / 2.0, 0.5)
                .expect("positive beta shapes")
        }))
    }

    pub fn evaluate(self, r: f64) -> f64 {
        let Some(beta) = self.0.filter(|_| r.is_finite()) else {
            return f64::NAN;
        };
        // The t test reduces to I_x(df/2, 1/2), where x is 1 - r^2.
        let x = (1.0 - r * r).clamp(0.0, 1.0);
        if x == 0.0 {
            return 0.0;
        }
        beta.evaluate(x).expect("x lies in the unit interval")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p_values_match_closed_forms() {
        // df = 1: the t distribution is Cauchy, P(|T| >= t) = 1 - 2 atan(t) / pi.
        for r in [0.1_f64, 0.5, 0.9, -0.7] {
            let t = r.abs() / (1.0 - r * r).sqrt();
            let expected = 1.0 - 2.0 * t.atan() / std::f64::consts::PI;
            assert!((p_value(r, 1) - expected).abs() < 1e-12, "{r}");
        }
        // df = 2: P(|T| >= t) = 1 - t / sqrt(2 + t^2).
        for r in [0.2_f64, 0.6, -0.95] {
            let t = r.abs() * (2.0 / (1.0 - r * r)).sqrt();
            let expected = 1.0 - t / (2.0 + t * t).sqrt();
            assert!((p_value(r, 2) - expected).abs() < 1e-12, "{r}");
        }
        assert_eq!(p_value(1.0, 10), 0.0);
        assert_eq!(p_value(0.0, 10), 1.0);
        assert!(p_value(f64::NAN, 10).is_nan());
    }

    #[test]
    fn degrees_of_freedom_follow_the_removed_space() -> Result<()> {
        assert_eq!(degrees_of_freedom(10, None)?, 8);
        let design = |names: &[&str], matrix: Vec<f64>| crate::design::DesignContract {
            schema_version: 1,
            formula: String::new(),
            purpose: crate::design::Purpose::Correlation,
            samples: (0..6).map(|i| format!("S{i}")).collect(),
            metadata: crate::metadata::FrozenMetadata {
                schema: Default::default(),
                columns: Default::default(),
            },
            coefficient_names: names.iter().map(|name| name.to_string()).collect(),
            matrix,
            offsets: Vec::new(),
            factor_references: Default::default(),
            rank: names.len(),
            residual_degrees_of_freedom: 6 - names.len(),
            contrasts: Vec::new(),
        };
        // Intercept plus one covariate: n - 3.
        let with_intercept = design(
            &["(Intercept)", "x"],
            (0..6).flat_map(|i| [1.0, i as f64]).collect(),
        );
        assert_eq!(degrees_of_freedom(6, Some(&with_intercept))?, 3);
        // Full dummy coding without an intercept spans the constant: also n - 3.
        let cell_means = design(
            &["A", "B"],
            (0..6)
                .flat_map(|i| if i < 3 { [1.0, 0.0] } else { [0.0, 1.0] })
                .collect(),
        );
        assert_eq!(degrees_of_freedom(6, Some(&cell_means))?, 3);
        assert_eq!(degrees_of_freedom(2, None)?, 0);
        assert!(p_value(0.5, 0).is_nan());
        Ok(())
    }
}
