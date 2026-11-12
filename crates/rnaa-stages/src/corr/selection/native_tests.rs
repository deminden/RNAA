//! Native/text equivalence and publication fences for the actual selected rows.
use super::super::matrix_input::{read_for_test, write_for_test};
use super::*;
use std::fs;

#[test]
fn native_selection_matches_text_for_every_selector_and_preserves_bits() -> Result<()> {
    let root = tempfile::tempdir()?;
    let text = root.path().join("input.tsv");
    fs::write(
        &text,
        "gene_id\tA\tB\nlow\t-0\t0\ntie_first\t0\t4\nhigh\t-3\t3\ntie_second\t2\t6\nmid\t1\t3\n",
    )?;
    let original = rnaa_formats::matrix::read_matrix_tsv(&text)?;
    let native = root.path().join("input.h5");
    write_for_test(&native, &original)?;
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
        let execute = |input: &Path, output: &Path| -> Result<PathBuf> {
            let Some(plan) = preflight_gene_selection_checked(input, &spec, &|| Ok(()))? else {
                return Ok(input.into());
            };
            select_genes_with_plan_checked(&plan, &spec, output, &|| Ok(()))
        };
        let expected = read_for_test(&execute(&text, &root.path().join("text-selected.h5"))?)?;
        let actual = read_for_test(&execute(&native, &root.path().join("native-selected.h5"))?)?;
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
    let matrix = rnaa_formats::matrix::MatrixData {
        row_ids: vec!["a".into(), "b".into(), "c".into()],
        col_ids: vec!["S1".into(), "S2".into()],
        values: vec![vec![1., 2.], vec![3., 4.], vec![4., 8.]],
    };
    write_for_test(&input, &matrix)?;
    let out_dir = root.path().join("output");
    fs::create_dir(&out_dir)?;
    let output = out_dir.join("selected.h5");
    fs::write(&output, b"previous selected")?;
    for failure in ["changed", "budget", "cancel"] {
        write_for_test(&input, &matrix)?;
        let mut plan = preflight_gene_selection_checked(&input, "topvar:2", &|| Ok(()))?.unwrap();
        if failure == "changed" {
            let mut changed = matrix.clone();
            changed.values[0][0] = 2.;
            let old_len = fs::metadata(&input)?.len();
            write_for_test(&input, &changed)?;
            assert_eq!(old_len, fs::metadata(&input)?.len());
        } else if failure == "budget" {
            plan.output_bytes = 1;
        }
        let result = select_genes_with_plan_checked(&plan, "topvar:2", &output, &|| {
            if failure == "cancel" && fs::read_dir(&out_dir)?.count() > 1 {
                bail!("cancelled after staging");
            }
            Ok(())
        });
        assert!(result.is_err(), "{failure}");
        if failure == "cancel" {
            assert!(format!("{:#}", result.unwrap_err()).contains("cancelled after staging"));
        }
        assert_eq!(fs::read(&output)?, b"previous selected", "{failure}");
        assert_eq!(fs::read_dir(&out_dir)?.count(), 1, "{failure}");
    }
    Ok(())
}
