//! Frozen-model parity, admission witnesses and bounded atomic output failures.
use super::*;
use crate::corr::{preflight_model_inputs, prepare_residualization};
use anyhow::Result;
use rnaa_analysis::design::DesignContract;
use rnaa_formats::matrix::fixture::{
    MatrixData, read_matrix, read_matrix_tsv, write_expression_hdf5,
};
use rnaa_storage::Fence;
use rnaa_storage::{
    ProjectPaths,
    error::{Condition, condition},
    metadata::MetadataConfig,
};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::Duration,
};

const MATRIX: &str = "gene_id\tS1\tS2\tS3\tS4\n\"a\tquoted\"\t1\t2\t3\t4\nb\t-0\t1\t9\t10\nc\t1e-300\t2\t4\t8\n\"d\nquoted\"\t1\t3\t5\t7\n";
const SHEET: &str = "sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n";

fn inputs(root: &Path) -> Result<(PathBuf, PathBuf, ProjectPaths)> {
    let matrix = root.join("matrix.tsv");
    let sheet = root.join("samples.tsv");
    fs::write(&matrix, MATRIX)?;
    fs::write(&sheet, SHEET)?;
    let paths = ProjectPaths::new(root.join("output"));
    fs::create_dir_all(&paths.corr_dir)?;
    Ok((matrix, sheet, paths))
}

fn frozen(matrix: &Path, sheet: &Path) -> Result<DesignContract> {
    let plan = preflight_model_inputs(matrix, sheet, &Fence::never())?;
    Ok(prepare_residualization(
        &plan,
        "~ condition",
        &MetadataConfig::default(),
        Default::default(),
        &Fence::never(),
    )?
    .contract)
}

fn plan_adjustment(
    matrix: &Path,
    sheet: &Path,
    model: Option<&DesignContract>,
    schema: &MetadataConfig,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<AdjustmentPlan> {
    let fence = Fence::unthrottled(check);
    let source = rnaa_storage::ManifestArtifact::snapshot_checked("MATRIX", matrix, &fence)?;
    preflight_adjustment(&source, sheet, model, schema, &fence)
}

/// The design written for `~ condition` over S1..S4 = A, A, B, B: an intercept
/// and one indicator for B, rank two.
fn assert_condition_design(path: &Path) -> Result<()> {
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

fn assert_residuals(matrix: &MatrixData, expected: &[[f64; 4]]) {
    assert_eq!(matrix.col_ids, ["S1", "S2", "S3", "S4"]);
    assert_eq!(matrix.values.len(), expected.len());
    for (actual, expected) in matrix.values.iter().zip(expected) {
        assert_eq!(actual.len(), expected.len());
        for (actual, expected) in actual.iter().zip(expected) {
            assert!((actual - expected).abs() <= 1e-12, "{actual} vs {expected}");
        }
    }
}

#[test]
fn frozen_adjustment_yields_group_mean_residuals_and_the_recorded_design() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    let schema = MetadataConfig::default();
    let model = frozen(&matrix, &sheet)?;
    let plan = plan_adjustment(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
    let adjusted = adjust_matrix(&plan, Some(&model), &schema, &paths, &Fence::never())?;
    assert_condition_design(&paths.corr_dir.join("model_design.json"))?;
    let actual = read_matrix(&adjusted)?;
    assert_eq!(actual.row_ids, ["a\tquoted", "b", "c", "d\nquoted"]);
    assert_residuals(
        &actual,
        &[
            [-0.5, 0.5, -0.5, 0.5],
            [-0.5, 0.5, -0.5, 0.5],
            [-1.0, 1.0, -2.0, 2.0],
            [-1.0, 1.0, -1.0, 1.0],
        ],
    );
    assert_eq!(
        plan.model_output_bytes(),
        fs::metadata(paths.corr_dir.join("model_design.json"))?.len()
    );
    assert_eq!(
        plan.output_bytes(),
        plan.matrix_output_bytes() + plan.model_output_bytes()
    );
    assert!(fs::metadata(adjusted)?.len() <= plan.matrix_output_bytes());
    Ok(())
}

#[test]
fn no_adjustment_never_opens_metadata_and_preserves_values() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    fs::remove_file(&sheet)?;
    let schema = MetadataConfig::default();
    let plan = plan_adjustment(&matrix, &sheet, None, &schema, &|| Ok(()))?;
    assert_eq!(plan.model_output_bytes(), 0);
    let adjusted = adjust_matrix(&plan, None, &schema, &paths, &Fence::never())?;
    let actual = read_matrix(&adjusted)?;
    let expected = read_matrix_tsv(&matrix)?;
    assert_eq!(actual.row_ids, expected.row_ids);
    assert_eq!(actual.col_ids, expected.col_ids);
    for (a, b) in actual
        .values
        .iter()
        .flatten()
        .zip(expected.values.iter().flatten())
    {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    assert!(!paths.corr_dir.join("model_design.json").exists());
    Ok(())
}

#[test]
fn frozen_adjustment_accepts_a_single_native_gene() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (text, sheet, paths) = inputs(root.path())?;
    fs::write(&text, "gene_id\tS1\tS2\tS3\tS4\ng1\t1\t3\t5\t8\n")?;
    let native = root.path().join("single-gene.h5");
    let data = read_matrix_tsv(&text)?;
    write_expression_hdf5(&native, &data, None)?;
    let schema = MetadataConfig::default();
    let model = frozen(&native, &sheet)?;
    let plan = plan_adjustment(&native, &sheet, Some(&model), &schema, &|| Ok(()))?;
    let adjusted = adjust_matrix(&plan, Some(&model), &schema, &paths, &Fence::never())?;
    let actual = read_matrix(&adjusted)?;
    assert_eq!(actual.row_ids, ["g1"]);
    assert_residuals(&actual, &[[-1.0, 1.0, -1.5, 1.5]]);
    assert_condition_design(&paths.corr_dir.join("model_design.json"))?;
    assert!(!paths.corr_dir.join("adjusted_matrix.tsv").exists());
    Ok(())
}

#[test]
fn preflight_checks_cancellation_and_adjustment_rejects_duplicate_genes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    let schema = MetadataConfig::default();
    fs::write(&matrix, MATRIX.replace("\nc\t", "\nb\t"))?;
    let source = rnaa_storage::ManifestArtifact::snapshot("MATRIX", &matrix)?;
    let error = preflight_adjustment(
        &source,
        &sheet,
        None,
        &schema,
        &Fence::new(&|| Err(Condition::Cancelled.into())),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    let plan = preflight_adjustment(&source, &sheet, None, &schema, &Fence::never())?;
    let error = adjust_matrix(&plan, None, &schema, &paths, &Fence::never()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 0);
    Ok(())
}

#[test]
fn changed_inputs_model_or_schema_cannot_publish_after_planning() -> Result<()> {
    for mutation in ["matrix", "metadata", "model", "schema", "order", "rank"] {
        let root = tempfile::tempdir()?;
        let (matrix, sheet, paths) = inputs(root.path())?;
        let mut schema = MetadataConfig::default();
        let mut model = frozen(&matrix, &sheet)?;
        let plan = plan_adjustment(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
        let output = paths.corr_dir.join("adjusted_matrix.h5");
        let design_output = paths.corr_dir.join("model_design.json");
        fs::write(&output, "previous matrix")?;
        fs::write(&design_output, "previous model")?;
        match mutation {
            "matrix" => fs::write(&matrix, MATRIX.replace("9\t", "8\t"))?,
            "metadata" => fs::write(&sheet, SHEET.replace("S1\tA", "S1\tB"))?,
            "model" => model.matrix[0] += 1.0,
            "schema" => {
                schema.columns.insert(
                    "unused".into(),
                    rnaa_storage::metadata::ColumnSpec::new(
                        rnaa_storage::metadata::ColumnType::Numeric,
                    ),
                );
            }
            "order" => model.samples.swap(0, 1),
            _ => model.rank = 1,
        }
        let error =
            adjust_matrix(&plan, Some(&model), &schema, &paths, &Fence::never()).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{mutation}: {error:#}"
        );
        assert_eq!(fs::read(&output)?, b"previous matrix", "{mutation}");
        assert_eq!(fs::read(&design_output)?, b"previous model", "{mutation}");
        assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 2);
    }
    Ok(())
}

#[test]
fn numerical_rank_and_sample_order_are_checked_against_the_frozen_contract() -> Result<()> {
    for mutation in ["order", "rank"] {
        let root = tempfile::tempdir()?;
        let (matrix, sheet, paths) = inputs(root.path())?;
        let schema = MetadataConfig::default();
        let mut model = frozen(&matrix, &sheet)?;
        if mutation == "order" {
            model.samples.swap(0, 1);
        } else {
            for row in model.matrix.chunks_mut(2) {
                row[1] = row[0];
            }
        }
        let plan = plan_adjustment(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
        let error =
            adjust_matrix(&plan, Some(&model), &schema, &paths, &Fence::never()).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InvalidInput),
            "{mutation}: {error:#}"
        );
        assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 0);
    }
    Ok(())
}

#[test]
fn output_cap_and_cancellation_preserve_previous_files_and_remove_staging() -> Result<()> {
    for failure in ["cap", "rows", "model"] {
        let root = tempfile::tempdir()?;
        let (matrix, sheet, paths) = inputs(root.path())?;
        let schema = MetadataConfig::default();
        let model = frozen(&matrix, &sheet)?;
        let mut plan = plan_adjustment(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
        let output = paths.corr_dir.join("adjusted_matrix.h5");
        let design_output = paths.corr_dir.join("model_design.json");
        fs::write(&output, "previous matrix")?;
        fs::write(&design_output, "previous model")?;
        if failure == "cap" {
            plan.matrix_output_bytes = 1;
        }
        let stage_checks = AtomicUsize::new(0);
        let check = || {
            let staged = fs::read_dir(&paths.corr_dir)?.count().saturating_sub(2);
            if staged > 0 {
                stage_checks.fetch_add(1, Relaxed);
            }
            if (failure == "rows" && stage_checks.load(Relaxed) == 2)
                || (failure == "model" && staged == 2)
            {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = adjust_matrix(
            &plan,
            Some(&model),
            &schema,
            &paths,
            &Fence::with_interval(&check, Duration::ZERO),
        )
        .unwrap_err();
        let expected = if failure == "cap" {
            Condition::ResourceRefused
        } else {
            Condition::Cancelled
        };
        assert_eq!(condition(&error), Some(expected), "{error:#}");
        assert_eq!(fs::read(&output)?, b"previous matrix");
        assert_eq!(fs::read(&design_output)?, b"previous model");
        assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 2);
    }
    Ok(())
}

#[test]
fn oversized_quoted_record_is_cancellable_during_consumption() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    fs::write(
        &matrix,
        format!(
            "gene_id\tS1\tS2\tS3\tS4\n\"{}\"\t1\t2\t3\t4\nb\t1\t2\t4\t6\n",
            "a\"\"\n".repeat(300_000)
        ),
    )?;
    let schema = MetadataConfig::default();
    let plan = plan_adjustment(&matrix, &sheet, None, &schema, &|| Ok(()))?;
    let checks = AtomicUsize::new(0);
    let error = adjust_matrix(
        &plan,
        None,
        &schema,
        &paths,
        &Fence::with_interval(
            &|| {
                checks.fetch_add(1, Relaxed);
                if checks.load(Relaxed) >= 6 {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            },
            Duration::ZERO,
        ),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(checks.load(Relaxed) >= 6);
    assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 0);
    Ok(())
}

#[test]
fn an_output_path_cannot_alias_its_input() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    let input = paths.corr_dir.join("adjusted_matrix.h5");
    let data = read_matrix_tsv(&matrix)?;
    write_expression_hdf5(&input, &data, None)?;
    let original = fs::read(&input)?;
    let schema = MetadataConfig::default();
    let plan = plan_adjustment(&input, &sheet, None, &schema, &|| Ok(()))?;
    let error = adjust_matrix(&plan, None, &schema, &paths, &Fence::never()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    assert_eq!(fs::read(input)?, original);
    Ok(())
}
