//! Least-squares projection of expression rows off a shared sample design.
use anyhow::Result;
use nalgebra::{DMatrix, DVector, DVectorView, Dyn, linalg::SVD};
use rnaa_runtime::error::Condition;

pub(crate) fn decompose_design(design: DMatrix<f64>, vectors: bool) -> (SVD<f64, Dyn, Dyn>, usize) {
    let dimension = design.nrows().max(design.ncols()) as f64;
    let svd = crate::portable::svd::sorted_svd_with_hypot(design, vectors, vectors, libm::hypot);
    let tolerance = svd.singular_values.iter().copied().fold(0.0_f64, f64::max)
        * dimension
        * f64::EPSILON
        * 100.0;
    let rank = svd
        .singular_values
        .iter()
        .filter(|value| **value > tolerance)
        .count();
    (svd, rank)
}

/// An orthonormal basis computed once for a cohort's design matrix.
pub struct ResidualProjection {
    rows: usize,
    basis: Option<Basis>,
}

struct Basis {
    spans_constant: bool,
    vectors: DMatrix<f64>,
    transpose: DMatrix<f64>,
    coefficients: DVector<f64>,
    fitted: DVector<f64>,
}

impl ResidualProjection {
    pub fn new(design: &DMatrix<f64>) -> Result<Self> {
        if design.ncols() == 0 {
            return Ok(Self {
                rows: design.nrows(),
                basis: None,
            });
        }
        if design.nrows() == 0 || design.iter().any(|value| !value.is_finite()) {
            return Err(Condition::InvalidInput
                .with_message("adjustment design requires finite values and at least one sample"));
        }
        // Decompose once for the whole cohort; never silently replace the requested fit.
        let (svd, rank) = decompose_design(design.clone(), true);
        if rank < design.ncols() {
            return Err(Condition::InvalidInput.with_message(
                "adjustment design is rank deficient; remove confounded or constant covariates",
            ));
        }
        if design.nrows().saturating_sub(rank) < 2 {
            return Err(Condition::InvalidInput.with_message(
                "adjustment design leaves fewer than two residual degrees of freedom",
            ));
        }
        let vectors = svd
            .u
            .ok_or_else(|| anyhow::anyhow!("SVD did not produce a basis"))?;
        let transpose = vectors.columns(0, rank).transpose();
        let mut coefficients = DVector::zeros(rank);
        let mut fitted = DVector::zeros(design.nrows());
        let spans_constant = design
            .column_iter()
            .any(|column| column[0] != 0.0 && column.iter().all(|value| *value == column[0]))
            || {
                // Project the unit constant vector using the existing basis and scratch.
                for (coefficient, column) in coefficients.iter_mut().zip(vectors.column_iter()) {
                    *coefficient = column.sum();
                }
                vectors.mul_to(&coefficients, &mut fitted);
                let tolerance = design.nrows() as f64 * f64::EPSILON * 100.0;
                fitted.iter().all(|value| (*value - 1.0).abs() <= tolerance)
            };
        Ok(Self {
            rows: design.nrows(),
            basis: Some(Basis {
                spans_constant,
                vectors,
                transpose,
                coefficients,
                fitted,
            }),
        })
    }

    pub fn rank(&self) -> usize {
        self.basis.as_ref().map_or(0, |basis| basis.vectors.ncols())
    }

    pub fn apply(&mut self, row: &mut [f64]) -> Result<()> {
        if row.len() != self.rows || row.iter().any(|value| !value.is_finite()) {
            return Err(Condition::InvalidInput.with_message(
                "residualization requires finite values and matching sample dimensions",
            ));
        }
        if let Some(basis) = &mut self.basis {
            if basis.spans_constant && row.iter().all(|value| *value == row[0]) {
                row.fill(0.0);
                return Ok(());
            }
            let y = DVectorView::from_slice(row, row.len());
            // Use the same matrix products per row with reusable output storage.
            let vectors = basis.vectors.columns(0, basis.coefficients.len());
            basis.transpose.mul_to(&y, &mut basis.coefficients);
            vectors.mul_to(&basis.coefficients, &mut basis.fitted);
            for (value, fitted) in row.iter_mut().zip(basis.fitted.iter()) {
                *value -= fitted;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exactly_constant_rows_follow_the_design_space() -> Result<()> {
        let intercept = DMatrix::from_element(4, 1, 1.0);
        let groups = DMatrix::from_row_slice(4, 2, &[1., 0., 1., 0., 0., 1., 0., 1.]);
        for design in [intercept, groups] {
            let mut row = [7.0; 4];
            ResidualProjection::new(&design)?.apply(&mut row)?;
            assert_eq!(row.map(f64::to_bits), [0; 4]);
        }
        for scale in [1.0, 1e15] {
            let slope = DMatrix::from_fn(4, 1, |row, _| (row + 1) as f64 * scale);
            let mut row = [7.0; 4];
            ResidualProjection::new(&slope)?.apply(&mut row)?;
            for (index, value) in row.iter().enumerate() {
                let expected = 7.0 - (70.0 / 30.0) * (index + 1) as f64;
                assert!((value - expected).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn rejects_saturated_design_and_removes_requested_effects() {
        let design = DMatrix::from_row_slice(4, 2, &[1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let mut adjusted = [1.0, 3.0, 10.0, 14.0];
        ResidualProjection::new(&design)
            .unwrap()
            .apply(&mut adjusted)
            .unwrap();
        for (actual, expected) in adjusted.iter().zip([-1.0, 1.0, -2.0, 2.0]) {
            assert!((actual - expected).abs() < 1e-10);
        }
        assert!(ResidualProjection::new(&DMatrix::identity(2, 2)).is_err());
    }

    #[test]
    fn uneven_batch_projection_matches_the_reference_bits() -> Result<()> {
        let design = DMatrix::from_fn(512, 24, |row, column| {
            f64::from(column == 0 || row % 24 == column)
        });
        let mut expression = (0..512)
            .map(|row| ((row * 3127 + row * row * 127) % 10003) as f64)
            .collect::<Vec<_>>();
        let mut projection = ResidualProjection::new(&design)?;
        assert_eq!(projection.rank(), 24);
        projection.apply(&mut expression)?;
        // Published nalgebra on Linux ARM64 produced these values. Its host
        // hypot on Linux x86-64 previously differed at all five indices.
        assert_eq!(
            [1, 6, 7, 9, 12].map(|index| expression[index].to_bits()),
            [
                0xc0a2_91a2_e8ba_2e98,
                0xc0a2_21a2_e8ba_2e8a,
                0x40a2_3045_d174_5d06,
                0x40b1_6055_5555_5552,
                0x4091_e800_0000_000c,
            ]
        );
        Ok(())
    }

    #[test]
    fn rowwise_projection_equals_the_normal_equations_residual() -> Result<()> {
        // Independent reference: solve (X'X) b = X'y by LU and take y - X b.
        let design = DMatrix::from_row_slice(
            6,
            3,
            &[
                1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 0.0, 1.0,
                2.0, 1.0,
            ],
        );
        let mut projection = ResidualProjection::new(&design)?;
        let gram = design.transpose() * &design;
        for i in 0..80 {
            let mut row = (0..6)
                .map(|j| ((i * 37 + j * j * 13) % 107) as f64 / 7.0 - 4.0)
                .collect::<Vec<_>>();
            let y = nalgebra::DVector::from_column_slice(&row);
            let coefficients = gram.clone().lu().solve(&(design.transpose() * &y)).unwrap();
            let expected = &y - &design * coefficients;
            projection.apply(&mut row)?;
            for (a, e) in row.iter().zip(expected.iter()) {
                assert!((a - e).abs() < 1e-12, "row {i}: {a} vs {e}");
            }
        }
        Ok(())
    }
}
