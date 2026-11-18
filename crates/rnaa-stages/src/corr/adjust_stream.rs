//! Convenience adapter for callers that prepare their own adjustment resources.
use super::{
    adjustment::{adjust_matrix_with_plan_checked, preflight_adjustment_checked},
    limits::AdjustmentEstimate,
    matrix_input::Rows,
    residualize::prepare_samples,
};
use anyhow::{Result, bail};
use rnaa_core::{metadata::MetadataConfig, model::AdjustedMatrix, paths::ProjectPaths};
use std::path::Path;

/// Compatibility entry point. The caller budgets model construction separately;
/// `estimate.output_bytes` caps the matrix only. Shared schedulers should freeze
/// the model first and use `preflight_adjustment_checked` and its planned runner,
/// which include both output files and avoid rebuilding the design.
/// The adjustment to apply (`none` or `residualize`) and its model formula.
#[derive(Clone, Copy)]
pub struct Adjustment<'a> {
    pub method: &'a str,
    pub model: &'a str,
}

pub fn adjust_matrix_streaming(
    matrix_path: &Path,
    samplesheet: &Path,
    adjustment: Adjustment<'_>,
    paths: &ProjectPaths,
    schema: &MetadataConfig,
    estimate: AdjustmentEstimate,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustedMatrix> {
    let Adjustment {
        method: adjustment,
        model,
    } = adjustment;
    let mut plan = preflight_adjustment_checked(matrix_path, samplesheet, None, schema, check)?;
    if plan.estimate.genes != estimate.genes
        || plan.estimate.samples != estimate.samples
        || plan.estimate.gene_id_bytes != estimate.gene_id_bytes
        || plan.estimate.input_bytes != estimate.input_bytes
    {
        bail!("matrix size or shape changed after adjustment admission");
    }
    let prepared = match adjustment {
        "none" => None,
        "residualize" => {
            let reader = Rows::open(&plan.matrix, plan.shape, true, check)?;
            let ids = reader.samples().to_vec();
            reader.finish()?;
            check()?;
            let prepared = prepare_samples(&ids, samplesheet, model, schema)?
                .contract
                .scientific();
            check()?;
            let model_plan = preflight_adjustment_checked(
                matrix_path,
                samplesheet,
                Some(&prepared),
                schema,
                check,
            )?;
            if model_plan.matrix != plan.matrix {
                bail!("matrix changed during adjustment preparation");
            }
            plan = model_plan;
            Some(prepared)
        }
        other => bail!("unsupported adjustment '{other}'; expected none or residualize"),
    };
    plan.matrix_output_bytes = estimate.output_bytes;
    adjust_matrix_with_plan_checked(&plan, prepared.as_ref(), schema, paths, check)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::estimate_adjustment;
    use rnaa_formats::matrix::read_matrix_tsv;
    use std::fs;

    #[test]
    fn streamed_adjustment_text_projection_matches_previous_outputs_byte_for_byte() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        let sheet = temp.path().join("samples.tsv");
        fs::write(
            &input,
            "gene_id\tS1\tS2\tS3\tS4\n\"a\tquoted\"\t1\t2\t3\t4\nb\t0\t1\t9\t10\nc\t1e-300\t2\t4\t8\n\"d\nquoted\"\t1\t3\t5\t7\n",
        )?;
        fs::write(&sheet, "sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n")?;
        let previous = ProjectPaths::new(temp.path().join("previous"));
        let current = ProjectPaths::new(temp.path().join("current"));
        fs::create_dir_all(&previous.corr_dir)?;
        fs::create_dir_all(&current.corr_dir)?;
        let schema = MetadataConfig::default();
        for mode in ["none", "residualize"] {
            let adjusted = adjust_matrix_streaming(
                &input,
                &sheet,
                Adjustment {
                    method: mode,
                    model: "~ condition",
                },
                &current,
                &schema,
                estimate_adjustment(&input, &sheet, mode == "residualize")?,
                &|| Ok(()),
            )?;
            if mode == "none" {
                let written = super::super::matrix_input::read_for_test(&adjusted.matrix_path)?;
                let original = read_matrix_tsv(&input)?;
                assert_eq!(written.row_ids, original.row_ids);
                assert_eq!(written.col_ids, original.col_ids);
                for (a, b) in written
                    .values
                    .iter()
                    .flatten()
                    .zip(original.values.iter().flatten())
                {
                    assert_eq!(a.to_bits(), b.to_bits(), "values pass through unchanged");
                }
            } else {
                super::super::residualize::assert_group_mean_residuals(
                    &adjusted.matrix_path,
                    &input,
                    &sheet,
                )?;
            }
            assert_eq!(adjusted.genes, ["a\tquoted", "b", "c", "d\nquoted"]);
            assert_eq!(adjusted.samples, ["S1", "S2", "S3", "S4"]);
        }
        Ok(())
    }

    #[test]
    fn streamed_adjustment_bounds_output_checks_input_and_honors_cancellation() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        let sheet = temp.path().join("samples.tsv");
        fs::write(&input, "gene_id\tS1\tS2\ng1\t1\t2\ng2\t3\t4\n")?;
        fs::write(&sheet, "sample_id\nS1\nS2\n")?;
        let paths = ProjectPaths::new(temp.path());
        fs::create_dir_all(&paths.corr_dir)?;
        let estimate = estimate_adjustment(&input, &sheet, false)?;
        let schema = MetadataConfig::default();
        let result = adjust_matrix_streaming(
            &input,
            &sheet,
            Adjustment {
                method: "none",
                model: "~ 1",
            },
            &paths,
            &schema,
            AdjustmentEstimate {
                output_bytes: 1,
                ..estimate
            },
            &|| Ok(()),
        );
        assert!(result.is_err());
        assert!(!paths.corr_dir.join("adjusted_matrix.h5").exists());
        let checks = std::cell::Cell::new(0);
        let result = adjust_matrix_streaming(
            &input,
            &sheet,
            Adjustment {
                method: "none",
                model: "~ 1",
            },
            &paths,
            &schema,
            estimate,
            &|| {
                checks.set(checks.get() + 1);
                if checks.get() == 3 {
                    bail!("cancelled in adjustment");
                }
                Ok(())
            },
        );
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("cancelled in adjustment")
        );
        assert!(
            adjust_matrix_streaming(
                &input,
                &sheet,
                Adjustment {
                    method: "none",
                    model: "~ 1",
                },
                &paths,
                &schema,
                AdjustmentEstimate {
                    input_bytes: estimate.input_bytes - 1,
                    ..estimate
                },
                &|| Ok(()),
            )
            .is_err()
        );
        fs::write(&input, "gene_id\tS1\tS2\ng1\t1\t2\ng1\t3\t4\n")?;
        assert!(
            adjust_matrix_streaming(
                &input,
                &sheet,
                Adjustment {
                    method: "none",
                    model: "~ 1",
                },
                &paths,
                &schema,
                estimate_adjustment(&input, &sheet, false)?,
                &|| Ok(()),
            )
            .is_err()
        );
        fs::write(&input, "gene_id\tS1\tS2\ng1\t100\t2\ng2\t3\t4\n")?;
        let earlier = estimate_adjustment(&input, &sheet, false)?;
        fs::write(&input, "gene_id\tS1\tS2\ng123\t1\t2\ng2\t3\t4\n")?;
        assert_eq!(fs::metadata(&input)?.len(), earlier.input_bytes);
        assert!(
            adjust_matrix_streaming(
                &input,
                &sheet,
                Adjustment {
                    method: "none",
                    model: "~ 1",
                },
                &paths,
                &schema,
                earlier,
                &|| Ok(()),
            )
            .unwrap_err()
            .to_string()
            .contains("shape changed")
        );
        Ok(())
    }

    #[test]
    fn convenience_adjustment_checks_cancellation_during_inspection() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        let sheet = temp.path().join("samples.tsv");
        let mut data = String::from("gene_id\tS1\tS2\n");
        for index in 0..600 {
            data.push_str(&format!("gene{index}\t{index}\t{}\n", index + 1));
        }
        fs::write(&input, data)?;
        fs::write(&sheet, "sample_id\nS1\nS2\n")?;
        let paths = ProjectPaths::new(temp.path());
        fs::create_dir_all(&paths.corr_dir)?;
        let estimate = estimate_adjustment(&input, &sheet, false)?;
        let checks = std::cell::Cell::new(0);
        let result = adjust_matrix_streaming(
            &input,
            &sheet,
            Adjustment {
                method: "none",
                model: "~ 1",
            },
            &paths,
            &MetadataConfig::default(),
            estimate,
            &|| {
                checks.set(checks.get() + 1);
                if checks.get() == 4 {
                    bail!("cancelled after rows");
                }
                Ok(())
            },
        );
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("cancelled after rows")
        );
        assert_eq!(checks.get(), 4);
        Ok(())
    }
}
