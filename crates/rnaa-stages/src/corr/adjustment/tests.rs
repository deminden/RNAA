//! Frozen-model parity, admission witnesses and bounded atomic output failures.
use super::*;
use crate::{corr::prepare_residualization, design::ScientificDesign};
use anyhow::{Result, bail};
use rnaa_core::{ProjectPaths, metadata::MetadataConfig};
use std::{
    cell::Cell,
    fs,
    path::{Path, PathBuf},
};

const MATRIX: &str = "gene_id\tS1\tS2\tS3\tS4\n\"a\tquoted\"\t1\t2\t3\t4\nb\t0\t1\t9\t10\nc\t1e-300\t2\t4\t8\n\"d\nquoted\"\t1\t3\t5\t7\n";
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

fn frozen(matrix: &Path, sheet: &Path) -> Result<ScientificDesign> {
    Ok(
        prepare_residualization(matrix, sheet, "~ condition", &MetadataConfig::default())?
            .contract
            .scientific(),
    )
}

#[test]
fn frozen_adjustment_matches_original_science_and_provenance_bytes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    let schema = MetadataConfig::default();
    let previous = ProjectPaths::new(root.path().join("previous"));
    fs::create_dir_all(&previous.corr_dir)?;
    super::super::residualize::legacy_adjust_for_test(
        &matrix,
        &sheet,
        "~ condition",
        &previous,
        &schema,
    )?;
    let model = frozen(&matrix, &sheet)?;
    let plan = preflight_adjustment_checked(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
    let adjusted =
        adjust_matrix_with_plan_checked(&plan, Some(&model), &schema, &paths, &|| Ok(()))?;
    assert_eq!(
        super::super::matrix_input::text_for_test(&adjusted.matrix_path)?,
        fs::read(previous.corr_dir.join("adjusted_matrix.tsv"))?
    );
    assert_eq!(
        fs::read(paths.corr_dir.join("model_design.json"))?,
        fs::read(previous.corr_dir.join("model_design.json"))?
    );
    assert_eq!(adjusted.genes, ["a\tquoted", "b", "c", "d\nquoted"]);
    assert_eq!(adjusted.samples, ["S1", "S2", "S3", "S4"]);
    assert_eq!(
        plan.model_output_bytes(),
        fs::metadata(paths.corr_dir.join("model_design.json"))?.len()
    );
    assert_eq!(
        plan.output_bytes(),
        plan.matrix_output_bytes() + plan.model_output_bytes()
    );
    assert!(fs::metadata(adjusted.matrix_path)?.len() <= plan.matrix_output_bytes());
    Ok(())
}

#[test]
fn no_adjustment_never_opens_metadata_and_preserves_values() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    fs::remove_file(&sheet)?;
    let schema = MetadataConfig::default();
    let plan = preflight_adjustment_checked(&matrix, &sheet, None, &schema, &|| Ok(()))?;
    assert_eq!(plan.model_output_bytes(), 0);
    let adjusted = adjust_matrix_with_plan_checked(&plan, None, &schema, &paths, &|| Ok(()))?;
    assert_eq!(
        super::super::matrix_input::read_for_test(&adjusted.matrix_path)?.values,
        rnaa_formats::matrix::read_matrix_tsv(&matrix)?.values
    );
    assert!(!paths.corr_dir.join("model_design.json").exists());
    Ok(())
}

#[test]
fn changed_inputs_model_or_schema_cannot_publish_after_planning() -> Result<()> {
    for mutation in ["matrix", "metadata", "model", "schema", "order", "rank"] {
        let root = tempfile::tempdir()?;
        let (matrix, sheet, paths) = inputs(root.path())?;
        let mut schema = MetadataConfig::default();
        let mut model = frozen(&matrix, &sheet)?;
        let plan =
            preflight_adjustment_checked(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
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
                    rnaa_core::metadata::ColumnSpec::new(rnaa_core::metadata::ColumnType::Numeric),
                );
            }
            "order" => model.samples.swap(0, 1),
            _ => model.rank = 1,
        }
        assert!(
            adjust_matrix_with_plan_checked(&plan, Some(&model), &schema, &paths, &|| Ok(()))
                .is_err(),
            "{mutation}"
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
        let plan =
            preflight_adjustment_checked(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
        let error =
            adjust_matrix_with_plan_checked(&plan, Some(&model), &schema, &paths, &|| Ok(()))
                .unwrap_err();
        assert!(error.to_string().contains(if mutation == "order" {
            "sample identities/order"
        } else {
            "rank deficient"
        }));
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
        let mut plan =
            preflight_adjustment_checked(&matrix, &sheet, Some(&model), &schema, &|| Ok(()))?;
        let output = paths.corr_dir.join("adjusted_matrix.h5");
        let design_output = paths.corr_dir.join("model_design.json");
        fs::write(&output, "previous matrix")?;
        fs::write(&design_output, "previous model")?;
        if failure == "cap" {
            plan.matrix_output_bytes = 1;
        }
        let stage_checks = Cell::new(0);
        let check = || {
            let staged = fs::read_dir(&paths.corr_dir)?.count().saturating_sub(2);
            if staged > 0 {
                stage_checks.set(stage_checks.get() + 1);
            }
            if (failure == "rows" && stage_checks.get() == 2) || (failure == "model" && staged == 2)
            {
                bail!("cancelled in adjustment {failure}");
            }
            Ok(())
        };
        let error = adjust_matrix_with_plan_checked(&plan, Some(&model), &schema, &paths, &check)
            .unwrap_err();
        assert!(
            format!("{error:#}").contains(if failure == "cap" {
                "reserved byte limit"
            } else {
                "cancelled in adjustment"
            }),
            "{error:#}"
        );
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
    let plan = preflight_adjustment_checked(&matrix, &sheet, None, &schema, &|| Ok(()))?;
    let checks = Cell::new(0);
    let error = adjust_matrix_with_plan_checked(&plan, None, &schema, &paths, &|| {
        checks.set(checks.get() + 1);
        if checks.get() >= 6 {
            bail!("cancelled while reading a long adjustment record");
        }
        Ok(())
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("cancelled while reading a long adjustment record"));
    assert!(checks.get() >= 6);
    assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), 0);
    Ok(())
}

#[test]
fn an_output_path_cannot_alias_its_input() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, paths) = inputs(root.path())?;
    let input = paths.corr_dir.join("adjusted_matrix.h5");
    let data = rnaa_formats::matrix::read_matrix_tsv(&matrix)?;
    let binary = rnaa_formats::matrix_h5::MatrixPlan::new(
        data.row_ids.len() as u64,
        data.col_ids.len() as u64,
        rnaa_formats::matrix_h5::MatrixKind::Expression,
        false,
        rnaa_formats::matrix_h5::MatrixPlan::labels_size(&data.row_ids, &data.col_ids, None)?,
    )?;
    let mut writer = rnaa_formats::matrix_h5::MatrixWriter::create(
        &input,
        binary,
        binary.output_bytes,
        &|| Ok(()),
    )?;
    for row in &data.values {
        writer.push_f64(row, &|| Ok(()))?;
    }
    writer.finish(&data.row_ids, &data.col_ids, None, &|| Ok(()))?;
    let original = fs::read(&input)?;
    let schema = MetadataConfig::default();
    let plan = preflight_adjustment_checked(&input, &sheet, None, &schema, &|| Ok(()))?;
    assert!(
        adjust_matrix_with_plan_checked(&plan, None, &schema, &paths, &|| Ok(()))
            .unwrap_err()
            .to_string()
            .contains("cannot replace an input")
    );
    assert_eq!(fs::read(input)?, original);
    Ok(())
}
