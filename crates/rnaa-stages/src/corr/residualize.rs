//! Design-aware matrix adjustment and residualization.
use super::model_inputs::load_samplesheet;
use anyhow::{Result, bail};
use nalgebra::DMatrix;
use rnaa_core::model::AdjustedMatrix;
use rnaa_core::paths::ProjectPaths;
#[cfg(test)]
use rnaa_formats::matrix::{read_matrix_tsv, write_matrix_tsv};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

#[derive(Debug, Clone, Default)]
pub struct Residualizer;

impl Residualizer {
    pub fn adjust(
        &self,
        matrix_path: &Path,
        samplesheet_path: &Path,
        model: &str,
        paths: &ProjectPaths,
    ) -> Result<AdjustedMatrix> {
        self.adjust_typed(
            matrix_path,
            samplesheet_path,
            model,
            paths,
            &rnaa_core::metadata::MetadataConfig::default(),
        )
    }
}

impl Residualizer {
    pub fn adjust_typed(
        &self,
        matrix_path: &Path,
        samplesheet_path: &Path,
        model: &str,
        paths: &ProjectPaths,
        schema: &rnaa_core::metadata::MetadataConfig,
    ) -> Result<AdjustedMatrix> {
        let estimate = super::limits::estimate_adjustment(matrix_path, samplesheet_path, true)?;
        super::adjust_stream::adjust_matrix_streaming(
            matrix_path,
            samplesheet_path,
            crate::corr::Adjustment {
                method: "residualize",
                model,
            },
            paths,
            schema,
            estimate,
            &|| Ok(()),
        )
    }
}

/// Independent expectation for `~ condition`: the least-squares residual of a
/// one-way model is each value minus the mean of its condition group. Checks
/// the adjusted matrix at `adjusted` against the TSV `input` and the two-column
/// sample sheet, within floating-point tolerance.
#[cfg(test)]
pub(super) fn assert_group_mean_residuals(
    adjusted: &Path,
    input: &Path,
    sheet: &Path,
) -> Result<()> {
    let input = read_matrix_tsv(input)?;
    let adjusted = super::matrix_input::read_for_test(adjusted)?;
    let groups = std::fs::read_to_string(sheet)?
        .lines()
        .skip(1)
        .map(|line| {
            let mut fields = line.split('\t');
            let sample = fields.next().unwrap_or_default().to_owned();
            (sample, fields.next().unwrap_or_default().to_owned())
        })
        .collect::<BTreeMap<_, _>>();
    assert_eq!(adjusted.row_ids, input.row_ids);
    assert_eq!(adjusted.col_ids, input.col_ids);
    for (gene, (row, out)) in input.values.iter().zip(&adjusted.values).enumerate() {
        for (column, (&value, &residual)) in row.iter().zip(out).enumerate() {
            let group = &groups[&input.col_ids[column]];
            let members = input
                .col_ids
                .iter()
                .zip(row)
                .filter(|(sample, _)| &groups[*sample] == group)
                .map(|(_, &x)| x)
                .collect::<Vec<_>>();
            let mean = members.iter().sum::<f64>() / members.len() as f64;
            let expected = value - mean;
            assert!(
                (residual - expected).abs() <= 1e-12 * (1.0 + value.abs() + mean.abs()),
                "gene {gene} sample {column}: {residual} vs {expected}"
            );
        }
    }
    Ok(())
}

/// The design written for `~ condition` over S1..S4 = A, A, B, B: an intercept
/// and one indicator for B, rank two.
#[cfg(test)]
pub(super) fn assert_condition_design(path: &Path) -> Result<()> {
    let design: serde_json::Value = serde_json::from_slice(&std::fs::read(path)?)?;
    assert_eq!(
        design["coefficient_names"].as_array().map(Vec::len),
        Some(2)
    );
    assert_eq!(
        design["matrix"],
        serde_json::json!([1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0])
    );
    assert_eq!(
        design["samples"],
        serde_json::json!(["S1", "S2", "S3", "S4"])
    );
    assert_eq!(design["rank"], 2);
    Ok(())
}

pub fn prepare_residualization(
    matrix: &Path,
    sheet: &Path,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
) -> Result<crate::design::PreparedDesign> {
    prepare_residualization_budgeted(matrix, None, sheet, formula, schema, Default::default())
}

/// Prepare the same design while keeping matrix-header reads within an admitted size.
pub fn prepare_residualization_exact(
    matrix: &Path,
    admitted_bytes: u64,
    sheet: &Path,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
) -> Result<crate::design::PreparedDesign> {
    prepare_residualization_budgeted(
        matrix,
        Some(admitted_bytes),
        sheet,
        formula,
        schema,
        Default::default(),
    )
}

/// Bound formula expansion using the caller's operational model-memory limit.
pub fn prepare_residualization_budgeted(
    matrix: &Path,
    admitted_bytes: Option<u64>,
    sheet: &Path,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
    limits: crate::design::CorrelationModelLimits,
) -> Result<crate::design::PreparedDesign> {
    prepare_residualization_budgeted_checked(
        matrix,
        admitted_bytes,
        sheet,
        formula,
        schema,
        limits,
        &|| Ok(()),
    )
}

pub fn prepare_residualization_budgeted_checked(
    matrix: &Path,
    admitted_bytes: Option<u64>,
    sheet: &Path,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
    limits: crate::design::CorrelationModelLimits,
    check: &impl Fn() -> Result<()>,
) -> Result<crate::design::PreparedDesign> {
    limits.validate_source(formula)?;
    let plan = super::preflight_model_inputs_checked(matrix, sheet, admitted_bytes, check)?;
    super::prepare_residualization_with_plan_checked(&plan, formula, schema, limits, check)
}

pub(super) fn prepare_samples(
    ids: &[String],
    sheet: &Path,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
) -> Result<crate::design::PreparedDesign> {
    build_design(ids, &load_samplesheet(sheet)?, formula, schema)
}

fn build_design(
    sample_ids: &[String],
    sample_metadata: &BTreeMap<String, BTreeMap<String, String>>,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
) -> Result<crate::design::PreparedDesign> {
    build_design_with_limits(
        sample_ids,
        sample_metadata,
        formula,
        schema,
        Default::default(),
    )
}

pub(super) fn build_design_with_limits(
    sample_ids: &[String],
    sample_metadata: &BTreeMap<String, BTreeMap<String, String>>,
    formula: &str,
    schema: &rnaa_core::metadata::MetadataConfig,
    limits: crate::design::CorrelationModelLimits,
) -> Result<crate::design::PreparedDesign> {
    let (headers, rows) = model_table(sample_ids, sample_metadata)?;
    crate::design::PreparedDesign::correlation(&headers, &rows, sample_ids, formula, schema, limits)
}

pub(super) fn model_table(
    sample_ids: &[String],
    sample_metadata: &BTreeMap<String, BTreeMap<String, String>>,
) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let headers = sample_metadata
        .values()
        .flat_map(|row| row.keys().cloned())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let rows = sample_ids
        .iter()
        .map(|sample| {
            let metadata = sample_metadata
                .get(sample)
                .ok_or_else(|| anyhow::anyhow!("sample '{sample}' missing from metadata"))?;
            Ok(headers
                .iter()
                .map(|header| metadata.get(header).cloned().unwrap_or_default())
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((headers, rows))
}

#[cfg(test)]
fn residualize_matrix(rows: &[Vec<f64>], design: &DMatrix<f64>) -> Result<Vec<Vec<f64>>> {
    if rows
        .iter()
        .any(|row| row.len() != design.nrows() || row.iter().any(|value| !value.is_finite()))
    {
        bail!("residualization requires finite values and matching sample dimensions");
    }
    let basis = residual_basis(design)?;
    Ok(rows
        .iter()
        .map(|row| residualize_row(row, basis.as_ref()))
        .collect())
}

pub(super) fn residual_basis(design: &DMatrix<f64>) -> Result<Option<(DMatrix<f64>, usize)>> {
    if design.ncols() == 0 {
        return Ok(None);
    }
    // Decompose once for the whole cohort; never silently replace the requested fit.
    let svd = design.clone().svd(true, true);
    let tolerance = svd.singular_values.iter().copied().fold(0.0_f64, f64::max)
        * (design.nrows().max(design.ncols()) as f64)
        * f64::EPSILON
        * 100.0;
    let rank = svd
        .singular_values
        .iter()
        .filter(|value| **value > tolerance)
        .count();
    if rank < design.ncols() {
        bail!("adjustment design is rank deficient; remove confounded or constant covariates");
    }
    if design.nrows().saturating_sub(rank) < 2 {
        bail!("adjustment design leaves fewer than two residual degrees of freedom");
    }
    let u = svd
        .u
        .ok_or_else(|| anyhow::anyhow!("SVD did not produce a basis"))?;
    Ok(Some((u, rank)))
}

pub(super) fn residualize_row(row: &[f64], basis: Option<&(DMatrix<f64>, usize)>) -> Vec<f64> {
    let Some((u, rank)) = basis else {
        return row.to_vec();
    };
    let basis = u.columns(0, *rank);
    let y = nalgebra::DVector::from_column_slice(row);
    let residual = &y - basis * (basis.transpose() * &y);
    residual.iter().copied().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convenience_adjustment_accepts_native_inputs_and_keeps_single_gene_support() -> Result<()> {
        use super::super::matrix_input::write_for_test;
        use std::fs;
        let root = tempfile::tempdir()?;
        let sheet = root.path().join("samples.tsv");
        fs::write(&sheet, "sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n")?;
        let schema = rnaa_core::metadata::MetadataConfig::default();
        for genes in [1, 4] {
            let matrix = rnaa_formats::matrix::MatrixData {
                row_ids: (0..genes).map(|i| format!("g{i}")).collect(),
                col_ids: (1..=4).map(|i| format!("S{i}")).collect(),
                values: (0..genes)
                    .map(|i| vec![i as f64 + 1., 3., 5., 8.])
                    .collect(),
            };
            let native = root.path().join("input.h5");
            let text = root.path().join("input.tsv");
            write_for_test(&native, &matrix)?;
            write_matrix_tsv(&text, &matrix)?;
            let previous = ProjectPaths::new(root.path().join("previous"));
            let current = ProjectPaths::new(root.path().join("current"));
            fs::create_dir_all(&previous.corr_dir)?;
            fs::create_dir_all(&current.corr_dir)?;
            let adjusted =
                Residualizer.adjust_typed(&native, &sheet, "~ condition", &current, &schema)?;
            assert_eq!(
                adjusted.matrix_path,
                current.corr_dir.join("adjusted_matrix.h5")
            );
            assert_group_mean_residuals(&adjusted.matrix_path, &text, &sheet)?;
            assert_condition_design(&current.corr_dir.join("model_design.json"))?;
            assert!(!current.corr_dir.join("adjusted_matrix.tsv").exists());
        }
        Ok(())
    }
    #[test]
    fn formula_parser_respects_interactions_and_intercept_removal() {
        let ids = (0..8).map(|i| format!("S{i}")).collect::<Vec<_>>();
        let metadata = ids
            .iter()
            .enumerate()
            .map(|(i, id)| {
                (
                    id.clone(),
                    BTreeMap::from([
                        (
                            "batch".into(),
                            if i % 4 < 2 { "A".into() } else { "B".into() },
                        ),
                        (
                            "condition".into(),
                            if i % 2 == 0 { "C".into() } else { "D".into() },
                        ),
                        ("x".into(), i.to_string()),
                    ]),
                )
            })
            .collect::<BTreeMap<_, _>>();
        let mut schema = rnaa_core::metadata::MetadataConfig::default();
        schema.columns.insert(
            "x".into(),
            rnaa_core::metadata::ColumnSpec::new(rnaa_core::metadata::ColumnType::Numeric),
        );
        let interaction = build_design(&ids, &metadata, "~ batch * condition", &schema).unwrap();
        assert_eq!(interaction.contract.coefficient_names.len(), 4);
        let no_intercept = build_design(&ids, &metadata, "~ 0 + x", &schema).unwrap();
        assert_eq!(no_intercept.contract.coefficient_names.len(), 1);
        for i in 0..8 {
            assert_eq!(no_intercept.contract.matrix[i], i as f64);
        }
        assert!(build_design(&ids, &metadata, "~ missing", &schema).is_err());
        assert!(build_design(&ids, &metadata, "~ offset(x)", &schema).is_err());
    }

    #[test]
    fn rejects_saturated_design_and_removes_requested_effects() {
        let design = DMatrix::from_row_slice(4, 2, &[1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let rows = vec![vec![1.0, 3.0, 10.0, 14.0]];
        let adjusted = residualize_matrix(&rows, &design).unwrap();
        for (actual, expected) in adjusted[0].iter().zip([-1.0, 1.0, -2.0, 2.0]) {
            assert!((actual - expected).abs() < 1e-10);
        }
        assert!(residualize_matrix(&[vec![1.0, 2.0]], &DMatrix::identity(2, 2)).is_err());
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
        let basis = residual_basis(&design)?;
        let gram = design.transpose() * &design;
        for i in 0..80 {
            let row = (0..6)
                .map(|j| ((i * 37 + j * j * 13) % 107) as f64 / 7.0 - 4.0)
                .collect::<Vec<_>>();
            let y = nalgebra::DVector::from_column_slice(&row);
            let coefficients = gram.clone().lu().solve(&(design.transpose() * &y)).unwrap();
            let expected = &y - &design * coefficients;
            let actual = residualize_row(&row, basis.as_ref());
            for (a, e) in actual.iter().zip(expected.iter()) {
                assert!((a - e).abs() < 1e-12, "row {i}: {a} vs {e}");
            }
        }
        Ok(())
    }
}
