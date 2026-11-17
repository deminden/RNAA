use super::*;
use rnaa_core::model::CorrelationMethod;

#[test]
fn primary_output_never_exceeds_the_reserved_bytes() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("network.tsv");
    let genes = ["a\tquoted", "b\"quoted", "c"].map(str::to_owned);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let prepared = Prepared::new(
        vec![
            vec![1.0, 2.0, 3.0],
            vec![3.0, 2.0, 1.0],
            vec![1.0, 3.0, 2.0],
        ],
        CorrelationMethod::Pearson,
    );
    for mode in [
        OutputMode::Dense,
        OutputMode::TopK { k: 1 },
        OutputMode::Threshold { min_abs_r: 0.0 },
    ] {
        write(
            Target {
                path: &path,
                mode: &mode,
                budget: u64::MAX,
            },
            &genes,
            &prepared,
            2,
            &pool,
            None,
            &|| Ok(()),
        )?;
        let expected = std::fs::read(&path)?;
        let bytes = expected.len() as u64;
        let limit = if matches!(mode, OutputMode::Dense) {
            use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan};
            MatrixPlan::new(
                genes.len() as u64,
                genes.len() as u64,
                MatrixKind::DenseCorrelation,
                false,
                MatrixPlan::labels_size(&genes, &genes, None)?,
            )?
            .output_bytes
        } else {
            bytes
        };
        assert!(bytes <= limit);
        write(
            Target {
                path: &path,
                mode: &mode,
                budget: limit,
            },
            &genes,
            &prepared,
            2,
            &pool,
            None,
            &|| Ok(()),
        )?;
        assert_eq!(std::fs::read(&path)?, expected);
        let error = write(
            Target {
                path: &path,
                mode: &mode,
                budget: limit - 1,
            },
            &genes,
            &prepared,
            2,
            &pool,
            None,
            &|| Ok(()),
        )
        .err()
        .expect("output exceeded limit");
        assert!(error.to_string().contains("reserved byte limit"));
        if matches!(mode, OutputMode::Dense) {
            assert_eq!(
                std::fs::read(&path)?,
                expected,
                "insufficient future-growth admission must not truncate the previous file"
            );
        } else {
            assert!(std::fs::metadata(&path)?.len() < bytes);
        }
    }
    Ok(())
}

#[test]
fn preflight_budget_covers_each_output_mode_with_quoted_identifiers() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let matrix_path = temp.path().join("matrix.tsv");
    let path = temp.path().join("network.tsv");
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let matrix = rnaa_formats::matrix::MatrixData {
        row_ids: vec!["a\tquoted".into(), "b\"quoted".into(), "c\nquoted".into()],
        col_ids: vec!["s1".into(), "s2".into(), "s3".into()],
        values: vec![
            vec![1.0, 2.0, 3.0],
            vec![3.0, 2.0, 1.0],
            vec![1.0, 3.0, 2.0],
        ],
    };
    rnaa_formats::matrix::write_matrix_tsv(&matrix_path, &matrix)?;
    let prepared = Prepared::new(matrix.values, CorrelationMethod::Pearson);
    for mode in [
        OutputMode::Dense,
        OutputMode::TopK { k: 2 },
        OutputMode::Threshold { min_abs_r: 0.0 },
    ] {
        let estimate = super::super::limits::CorrelationLimits::default().preflight(
            &matrix_path,
            CorrelationMethod::Pearson,
            &mode,
            1,
        )?;
        write(
            Target {
                path: &path,
                mode: &mode,
                budget: u64::try_from(estimate.output_bytes)?,
            },
            &matrix.row_ids,
            &prepared,
            2,
            &pool,
            None,
            &|| Ok(()),
        )?;
        assert!(u128::from(std::fs::metadata(&path)?.len()) <= estimate.output_bytes);
    }
    Ok(())
}

#[test]
fn cancellation_is_checked_between_tiles() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("network.tsv");
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let genes = (0..8).map(|i| format!("g{i}")).collect::<Vec<_>>();
    let prepared = Prepared::new(
        (0..8)
            .map(|i| vec![i as f64, (i + 1) as f64, (i + 2) as f64])
            .collect(),
        CorrelationMethod::Pearson,
    );
    let calls = std::cell::Cell::new(0);
    let result = write(
        Target {
            path: &path,
            mode: &OutputMode::Dense,
            budget: u64::MAX,
        },
        &genes,
        &prepared,
        2,
        &pool,
        None,
        &|| {
            calls.set(calls.get() + 1);
            if calls.get() == 5 {
                anyhow::bail!("cancelled between tiles");
            }
            Ok(())
        },
    );
    assert!(
        result
            .err()
            .expect("must cancel")
            .to_string()
            .contains("cancelled between tiles")
    );
    assert_eq!(calls.get(), 5);
    Ok(())
}
