use super::*;
use rnaa_formats::matrix::fixture::read_matrix;
use rnaa_formats::matrix::fixture::read_matrix_tsv;
use rnaa_storage::ProjectPaths;
use rnaa_storage::error::{Condition, condition};
use std::time::Duration;
use std::{
    fs,
    path::{Path, PathBuf},
};

fn selection_fixture() -> Result<(tempfile::TempDir, ProjectPaths, PathBuf)> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let input = root.path().join("matrix.tsv");
    Ok((root, paths, input))
}

fn select(paths: &ProjectPaths, input: &Path, spec: &str) -> Result<PathBuf> {
    materialize(paths, input, spec, &|| Ok(()))
}

#[test]
fn streaming_selection_preserves_order_ties_and_numeric_values() -> Result<()> {
    let (temp, paths, input) = selection_fixture()?;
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
        let selected = read_matrix(&select(&paths, &input, &spec)?)?;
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
    let (_temp, paths, input) = selection_fixture()?;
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
    let (_temp, paths, input) = selection_fixture()?;
    let mut content = String::from("gene_id\tA\tB\n");
    for index in 0..600 {
        content.push_str(&format!("g{index}\t{index}\t{}\n", index + 1));
    }
    fs::write(&input, content)?;
    for fail_at in [2, 5] {
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
        let calls = AtomicUsize::new(0);
        let result = materialize(&paths, &input, "topvar:300", &|| {
            calls.fetch_add(1, Relaxed);
            if calls.load(Relaxed) == fail_at {
                return Err(Condition::Cancelled.with_message("cancelled for test"));
            }
            Ok(())
        });
        assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
        assert_eq!(calls.load(Relaxed), fail_at);
    }
    Ok(())
}

#[test]
fn top_variance_matches_stable_full_sort_across_limits() -> Result<()> {
    let (_temp, paths, input) = selection_fixture()?;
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
        let output = read_matrix(&select(&paths, &input, &format!("topvar:{limit}"))?)?;
        let wanted = expected
            .iter()
            .take(limit)
            .map(|(index, _)| original.row_ids[*index].as_str())
            .collect::<Vec<_>>();
        assert_eq!(output.row_ids, wanted, "limit {limit}");
    }
    Ok(())
}

#[test]
fn top_variance_matches_an_independent_full_sort_on_generated_matrices() -> Result<()> {
    use std::fmt::Write as _;
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    fs::create_dir_all(&paths.corr_dir)?;
    for seed in 1..=24 {
        let samples = 2 << (seed % 4);
        let rows = 12 + seed;
        let limit = 2 + (seed * 11) % (rows - 2);
        let input = temp.path().join(format!("matrix-{seed}.tsv"));
        let mut content = String::from("gene_id");
        for index in 0..samples {
            write!(content, "\tS{index}")?;
        }
        let mut scores = Vec::new();
        for index in 0..rows {
            let values: Vec<i64> = (0..samples)
                .map(|sample| (((index % 11 + 1) * (sample * 7 + seed)) % 19) as i64 - 9)
                .collect();
            write!(content, "\ng{index}")?;
            for value in &values {
                write!(content, "\t{value}")?;
            }
            // Sum of squared pair differences is proportional to variance for
            // a fixed sample count. Integer arithmetic preserves exact ties.
            let distance = values
                .iter()
                .flat_map(|a| values.iter().map(move |b| (a - b).pow(2)))
                .sum::<i64>();
            scores.push((std::cmp::Reverse(distance), index));
        }
        content.push('\n');
        fs::write(&input, content)?;
        scores.sort();
        let expected = scores
            .iter()
            .take(limit)
            .map(|(_, index)| format!("g{index}"))
            .collect::<Vec<_>>();
        let output = read_matrix(&select(&paths, &input, &format!("topvar:{limit}"))?)?;
        assert_eq!(output.row_ids, expected, "seed {seed}");
    }
    Ok(())
}

fn materialize(
    paths: &ProjectPaths,
    input: &Path,
    spec: &str,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<PathBuf> {
    let fence = &Fence::with_interval(check, Duration::ZERO);
    let spec = spec.parse()?;
    let matrix = rnaa_storage::ManifestArtifact::snapshot_checked("MATRIX", input, fence)?;
    let Some(plan) = preflight_gene_selection(&matrix, None, &spec, fence)? else {
        return Ok(input.to_path_buf());
    };
    select_genes(&plan, &paths.corr_dir.join("selected_matrix.h5"), fence)
}

#[test]
fn selection_preserves_bom_identifiers_quoted_fields_and_unterminated_records() -> Result<()> {
    let (_temp, paths, input) = selection_fixture()?;
    fs::write(
        &input,
        "\u{feff}gene_id\t\"A\t1\"\tB\r\nc\t1\t1\r\n\u{feff}b\t-3\t3\r\n\"a\"\"x\t\nid\"\t0\t4",
    )?;
    let selected = read_matrix(&select(&paths, &input, "topvar:2")?)?;
    assert_eq!(selected.col_ids, ["A\t1", "B"]);
    assert_eq!(selected.row_ids, ["\u{feff}b", "a\"x\t\nid"]);
    assert_eq!(selected.values, [vec![-3.0, 3.0], vec![0.0, 4.0]]);
    Ok(())
}

#[test]
fn changed_sources_caps_and_cancellation_preserve_the_existing_selection() -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    let (_temp, paths, input) = selection_fixture()?;
    let output = paths.corr_dir.join("selected_matrix.h5");
    let original = "gene_id\tA\tB\na\t0\t4\nb\t-3\t3\nc\t1\t1\n";
    fs::write(&input, original)?;
    fs::write(&output, "previous")?;
    let spec = "topvar:2".parse()?;
    let plan = preflight_gene_selection(
        &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &input)?,
        None,
        &spec,
        &Fence::never(),
    )?
    .unwrap();
    let original_count = fs::read_dir(&paths.corr_dir)?.count();
    for change in ["selected", "unselected", "cancel"] {
        let changed = AtomicBool::new(false);
        let result = select_genes(
            &plan,
            &output,
            &Fence::with_interval(
                &|| {
                    if !changed.load(Relaxed)
                        && fs::read_dir(&paths.corr_dir)?.count() > original_count
                    {
                        changed.store(true, Relaxed);
                        if change == "cancel" {
                            return Err(Condition::Cancelled.into());
                        }
                        let text = if change == "selected" {
                            original.replace("-3", "-9")
                        } else {
                            original.replace("c\t1\t1", "c\t8\t1")
                        };
                        fs::write(&input, text)?;
                    }
                    Ok(())
                },
                Duration::ZERO,
            ),
        );
        let error = result.unwrap_err();
        assert!(changed.load(Relaxed));
        let expected = if change == "cancel" {
            Condition::Cancelled
        } else {
            Condition::InputChanged
        };
        assert_eq!(condition(&error), Some(expected), "{error:#}");
        assert_eq!(fs::read(&output)?, b"previous");
        assert_eq!(fs::read_dir(&paths.corr_dir)?.count(), original_count);
        fs::write(&input, original)?;
    }
    let mut capped = plan.clone();
    capped.output_bytes = 1;
    let error = select_genes(&capped, &output, &Fence::never()).unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::ResourceRefused),
        "{error:#}"
    );
    assert_eq!(fs::read(&output)?, b"previous");
    let error = select_genes(&plan, &input, &Fence::never()).unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InvalidInput),
        "{error:#}"
    );
    assert_eq!(fs::read_to_string(&input)?, original);
    let obsolete_output = output.with_extension("tsv");
    let error = select_genes(&plan, &obsolete_output, &Fence::never()).unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InvalidInput),
        "{error:#}"
    );
    assert!(!obsolete_output.exists());
    let fence = Fence::unthrottled(&|| Err(Condition::Cancelled.into()));
    let mut record = crate::corr::limits::SelectedRecord::new(&b""[..], plan.shape, &fence);
    let error = std::io::Read::read(&mut record, &mut [0]).unwrap_err();
    assert_eq!(condition(&error.into()), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn planning_binds_gene_files_and_execution_refuses_growth_before_decoding() -> Result<()> {
    let root = tempfile::tempdir()?;
    let input = root.path().join("matrix.tsv");
    let genes = root.path().join("genes.txt");
    let output = root.path().join("selection.h5");
    fs::write(&input, "gene_id\tA\tB\na\t1\t2\nb\t3\t4\nc\t5\t6\n")?;
    fs::write(&genes, "a\nb\n")?;
    fs::write(&output, "previous")?;
    let spec = format!("genes:{}", genes.display()).parse()?;
    let plan = preflight_gene_selection(
        &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &input)?,
        None,
        &spec,
        &Fence::never(),
    )?
    .unwrap();
    fs::write(&genes, "a\nc\n")?;
    assert!(select_genes(&plan, &output, &Fence::never()).is_err());
    assert_eq!(fs::read(&output)?, b"previous");
    fs::write(&genes, "a\nb\n")?;
    fs::write(
        &input,
        "gene_id\tA\tB\na\t1\t2\nb\t3\t4\nc\t5\t6\nd\t7\t8\n",
    )?;
    assert!(select_genes(&plan, &output, &Fence::never()).is_err());
    assert_eq!(fs::read(&output)?, b"previous");
    assert!(
        preflight_gene_selection(
            &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &input)?,
            None,
            &"all".parse()?,
            &Fence::never()
        )?
        .is_none()
    );
    Ok(())
}
