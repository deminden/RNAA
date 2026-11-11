use super::*;
use rnaa_core::ProjectPaths;
use rnaa_formats::matrix::read_matrix_tsv;
use std::{
    fs,
    path::{Path, PathBuf},
};

fn select(paths: &ProjectPaths, input: &Path, spec: &str) -> Result<PathBuf> {
    materialize(paths, input, spec, &|| Ok(()))
}

#[test]
fn streaming_selection_preserves_order_ties_and_numeric_values() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = temp.path().join("matrix.tsv");
    fs::write(
        &input,
        "gene_id\tA\tB\nlow\t1\t1\ntie_first\t0\t4\nhigh\t-3\t3\ntie_second\t2\t6\nmid\t1\t3\n",
    )?;
    let genes = temp.path().join("genes.txt");
    fs::write(&genes, "mid\ntie_first\n")?;
    let cases = [
        (
            "topvar:3".to_owned(),
            vec!["high", "tie_first", "tie_second"],
        ),
        ("topvar:2".to_owned(), vec!["high", "tie_first"]),
        (
            "mean_gt:1".to_owned(),
            vec!["tie_first", "tie_second", "mid"],
        ),
        ("regex:^tie_".to_owned(), vec!["tie_first", "tie_second"]),
        (
            format!("genes:{}", genes.display()),
            vec!["tie_first", "mid"],
        ),
    ];
    let source = read_matrix_tsv(&input)?;
    for (spec, expected) in cases {
        let selected = read_matrix_tsv(&select(&paths, &input, &spec)?)?;
        assert_eq!(selected.row_ids, expected, "{spec}");
        for (gene, values) in selected.row_ids.iter().zip(&selected.values) {
            let index = source.row_ids.iter().position(|item| item == gene).unwrap();
            assert_eq!(*values, source.values[index], "{spec}: {gene}");
        }
    }
    assert_eq!(select(&paths, &input, "topvar:20")?, input);
    Ok(())
}

#[test]
fn selection_validates_unselected_rows_and_rejects_too_few() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = temp.path().join("matrix.tsv");
    for invalid in [
        "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\nbad\tNaN\t0\n",
        "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\ng1\t0\t0\n",
        "gene_id\tA\tA\ng1\t1\t2\ng2\t3\t4\n",
        "gene_id\tA\tB\ng1\t1\t2\ng2\t3\n",
    ] {
        fs::write(&input, invalid)?;
        assert!(select(&paths, &input, "regex:^g").is_err());
    }
    fs::write(&input, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
    assert!(select(&paths, &input, "regex:^g1$").is_err());
    Ok(())
}

#[test]
fn cancellation_is_checked_during_scan_and_output() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = temp.path().join("matrix.tsv");
    let mut content = String::from("gene_id\tA\tB\n");
    for index in 0..600 {
        content.push_str(&format!("g{index}\t{index}\t{}\n", index + 1));
    }
    fs::write(&input, content)?;
    for fail_at in [2, 5] {
        let calls = std::cell::Cell::new(0);
        let result = materialize(&paths, &input, "topvar:300", &|| {
            calls.set(calls.get() + 1);
            if calls.get() == fail_at {
                bail!("cancelled for test");
            }
            Ok(())
        });
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("cancelled for test")
        );
        assert_eq!(calls.get(), fail_at);
    }
    Ok(())
}

#[test]
fn top_variance_matches_stable_full_sort_across_limits() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = temp.path().join("matrix.tsv");
    let mut content = String::from("gene_id\tA\tB\tC\n");
    for index in 0..73 {
        let value = index % 7;
        content.push_str(&format!("g{index}\t{value}\t0\t{}\n", -value));
    }
    content.push_str("extreme_a\t1e308\t-1e308\t0\nextreme_b\t-1e308\t1e308\t0\n");
    fs::write(&input, content)?;
    let original = read_matrix_tsv(&input)?;
    let mut expected = original
        .values
        .iter()
        .enumerate()
        .map(|(index, values)| {
            let mean = values.iter().sum::<f64>() / values.len() as f64;
            let variance = values
                .iter()
                .map(|value| (value - mean) * (value - mean))
                .sum::<f64>()
                / values.len() as f64;
            (index, variance)
        })
        .collect::<Vec<_>>();
    expected.sort_by(|a, b| b.1.total_cmp(&a.1));
    for limit in [2, 3, 7, 8, 17, 50, 74] {
        let output = read_matrix_tsv(&select(&paths, &input, &format!("topvar:{limit}"))?)?;
        let wanted = expected
            .iter()
            .take(limit)
            .map(|(index, _)| original.row_ids[*index].as_str())
            .collect::<Vec<_>>();
        assert_eq!(output.row_ids, wanted, "limit {limit}");
    }
    Ok(())
}

fn materialize(
    paths: &ProjectPaths,
    input: &Path,
    spec: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<PathBuf> {
    let Some(plan) = preflight_gene_selection_checked(input, spec, check)? else {
        return Ok(input.to_path_buf());
    };
    select_genes_with_plan_checked(
        &plan,
        spec,
        &paths.corr_dir.join("selected_matrix.tsv"),
        check,
    )
}

#[test]
fn selection_preserves_bom_identifiers_quoted_fields_and_unterminated_records() -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = root.path().join("matrix.tsv");
    fs::write(
        &input,
        "\u{feff}gene_id\t\"A\t1\"\tB\r\nc\t1\t1\r\n\u{feff}b\t-3\t3\r\n\"a\"\"x\t\nid\"\t0\t4",
    )?;
    let selected = read_matrix_tsv(&select(&paths, &input, "topvar:2")?)?;
    assert_eq!(selected.col_ids, ["A\t1", "B"]);
    assert_eq!(selected.row_ids, ["\u{feff}b", "a\"x\t\nid"]);
    assert_eq!(selected.values, [vec![-3.0, 3.0], vec![0.0, 4.0]]);
    Ok(())
}

#[test]
fn changed_sources_caps_and_cancellation_preserve_the_existing_selection() -> Result<()> {
    use std::cell::Cell;
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = root.path().join("matrix.tsv");
    let output = paths.corr_dir.join("selected_matrix.tsv");
    let original = "gene_id\tA\tB\na\t0\t4\nb\t-3\t3\nc\t1\t1\n";
    fs::write(&input, original)?;
    fs::write(&output, "previous")?;
    let plan = preflight_gene_selection_checked(&input, "topvar:2", &|| Ok(()))?.unwrap();
    let original_count = fs::read_dir(&paths.corr_dir)?.count();
    for change in ["selected", "unselected", "cancel"] {
        let changed = Cell::new(false);
        let result = select_genes_with_plan_checked(&plan, "topvar:2", &output, &|| {
            if !changed.get() && fs::read_dir(&paths.corr_dir)?.count() > original_count {
                changed.set(true);
                if change == "cancel" {
                    bail!("cancelled while writing selection");
                }
                let text = if change == "selected" {
                    original.replace("-3", "-9")
                } else {
                    original.replace("c\t1\t1", "c\t8\t1")
                };
                fs::write(&input, text)?;
            }
            Ok(())
        });
        let message = format!("{:#}", result.unwrap_err());
        assert!(changed.get());
        assert!(
            message.contains(if change == "cancel" {
                "cancelled while writing"
            } else if change == "selected" {
                "selected row changed"
            } else {
                "input changed before publication"
            }),
            "{message}"
        );
        assert_eq!(fs::read(&output)?, b"previous");
        assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), original_count);
        fs::write(&input, original)?;
    }
    let mut capped = plan.clone();
    capped.output_bytes = 1;
    let error =
        select_genes_with_plan_checked(&capped, "topvar:2", &output, &|| Ok(())).unwrap_err();
    assert!(format!("{error:#}").contains("reserved byte limit"));
    assert_eq!(fs::read(&output)?, b"previous");
    assert!(select_genes_with_plan_checked(&plan, "topvar:2", &input, &|| Ok(())).is_err());
    assert_eq!(fs::read_to_string(&input)?, original);
    Ok(())
}

#[test]
fn planning_binds_gene_files_and_execution_refuses_growth_before_decoding() -> Result<()> {
    let root = tempfile::tempdir()?;
    let input = root.path().join("matrix.tsv");
    let genes = root.path().join("genes.txt");
    let output = root.path().join("selection.tsv");
    fs::write(&input, "gene_id\tA\tB\na\t1\t2\nb\t3\t4\nc\t5\t6\n")?;
    fs::write(&genes, "a\nb\n")?;
    fs::write(&output, "previous")?;
    let spec = format!("genes:{}", genes.display());
    let plan = preflight_gene_selection_checked(&input, &spec, &|| Ok(()))?.unwrap();
    fs::write(&genes, "a\nc\n")?;
    assert!(select_genes_with_plan_checked(&plan, &spec, &output, &|| Ok(())).is_err());
    assert_eq!(fs::read(&output)?, b"previous");
    fs::write(&genes, "a\nb\n")?;
    fs::write(
        &input,
        "gene_id\tA\tB\na\t1\t2\nb\t3\t4\nc\t5\t6\nd\t7\t8\n",
    )?;
    assert!(select_genes_with_plan_checked(&plan, &spec, &output, &|| Ok(())).is_err());
    assert_eq!(fs::read(&output)?, b"previous");
    assert!(
        preflight_gene_selection_checked(&root.path().join("missing"), "all", &|| Ok(()))?
            .is_none()
    );
    Ok(())
}
