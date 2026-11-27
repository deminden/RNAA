//! Native/text equivalence and publication fences for the actual selected rows.
use super::*;
use rnaa_formats::matrix::fixture::{read_matrix, write_expression_hdf5};
use rnaa_storage::error::{Condition, condition};
use std::fs;
use std::time::Duration;

#[test]
fn native_selection_matches_text_for_every_selector_and_preserves_bits() -> Result<()> {
    let root = tempfile::tempdir()?;
    let text = root.path().join("input.tsv");
    fs::write(
        &text,
        "gene_id\tA\tB\nlow\t-0\t0\ntie_first\t0\t4\nhigh\t-3\t3\ntie_second\t2\t6\nmid\t1\t3\n",
    )?;
    let original = rnaa_formats::matrix::fixture::read_matrix_tsv(&text)?;
    let native = root.path().join("input.h5");
    write_expression_hdf5(&native, &original, None)?;
    let list = root.path().join("genes.txt");
    fs::write(&list, "low\ntie_first\nmid\n")?;
    for spec in [
        "all".to_owned(),
        "topvar:2".into(),
        "topvar:3".into(),
        "topvar:100".into(),
        "mean_gt:1".into(),
        "regex:^(low|tie_)".into(),
        format!("genes:{}", list.display()),
    ] {
        let parsed = spec.parse()?;
        let execute = |input: &Path, output: &Path| -> Result<PathBuf> {
            let Some(plan) = preflight_gene_selection(
                &rnaa_storage::ManifestArtifact::snapshot("MATRIX", input)?,
                None,
                &parsed,
                &Fence::never(),
            )?
            else {
                return Ok(input.into());
            };
            select_genes(&plan, output, &Fence::never())
        };
        let expected = read_matrix(&execute(&text, &root.path().join("text-selected.h5"))?)?;
        let actual = read_matrix(&execute(&native, &root.path().join("native-selected.h5"))?)?;
        assert_eq!(actual.row_ids, expected.row_ids, "{spec}");
        assert_eq!(actual.col_ids, expected.col_ids, "{spec}");
        for (actual, expected) in actual
            .values
            .iter()
            .flatten()
            .zip(expected.values.iter().flatten())
        {
            assert_eq!(actual.to_bits(), expected.to_bits(), "{spec}");
        }
    }
    Ok(())
}

#[test]
fn native_selection_changed_bytes_budget_and_late_cancellation_preserve_output() -> Result<()> {
    let root = tempfile::tempdir()?;
    let input = root.path().join("input.h5");
    let matrix = rnaa_formats::matrix::fixture::MatrixData {
        row_ids: vec!["a".into(), "b".into(), "c".into()],
        col_ids: vec!["S1".into(), "S2".into()],
        values: vec![vec![1., 2.], vec![3., 4.], vec![4., 8.]],
    };
    write_expression_hdf5(&input, &matrix, None)?;
    let out_dir = root.path().join("output");
    fs::create_dir(&out_dir)?;
    let output = out_dir.join("selected.h5");
    fs::write(&output, b"previous selected")?;
    let spec = "topvar:2".parse()?;
    for failure in ["changed", "budget", "cancel"] {
        write_expression_hdf5(&input, &matrix, None)?;
        let mut plan = preflight_gene_selection(
            &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &input)?,
            None,
            &spec,
            &Fence::never(),
        )?
        .unwrap();
        if failure == "changed" {
            let mut changed = matrix.clone();
            changed.values[0][0] = 2.;
            let old_len = fs::metadata(&input)?.len();
            write_expression_hdf5(&input, &changed, None)?;
            assert_eq!(old_len, fs::metadata(&input)?.len());
        } else if failure == "budget" {
            plan.output_bytes = 1;
        }
        let result = select_genes(
            &plan,
            &output,
            &Fence::with_interval(
                &|| {
                    if failure == "cancel" && fs::read_dir(&out_dir)?.count() > 1 {
                        return Err(Condition::Cancelled.with_message("cancelled after staging"));
                    }
                    Ok(())
                },
                Duration::ZERO,
            ),
        );
        assert!(result.is_err(), "{failure}");
        if failure == "cancel" {
            assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
        }
        assert_eq!(fs::read(&output)?, b"previous selected", "{failure}");
        assert_eq!(fs::read_dir(&out_dir)?.count(), 1, "{failure}");
    }
    Ok(())
}
