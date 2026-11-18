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

/// Rows long enough that blocked products round differently from per-pair
/// dot products, with duplicated, constant and tied rows.
fn long_rows(genes: usize, samples: usize) -> Vec<Vec<f64>> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let base = (0..samples).map(|_| next()).collect::<Vec<_>>();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    for gene in 0..genes {
        let row = match gene % 7 {
            0 if gene > 0 => rows[gene / 2].clone(),
            1 => vec![2.5; samples],
            2 => (0..samples).map(|_| (next() * 3.0).floor()).collect(),
            _ => base.iter().map(|value| value + 0.2 * next()).collect(),
        };
        rows.push(row);
    }
    rows
}

#[test]
fn fast_tiles_stay_within_tolerance_of_reference_tiles() {
    for method in [
        CorrelationMethod::Pearson,
        CorrelationMethod::Spearman,
        CorrelationMethod::Bicor,
    ] {
        let prepared = Prepared::new(long_rows(90, 301), method);
        let tolerance = prepared.approximation_tolerance();
        let reference = prepared.block(0..90, 0..90);
        let fast = prepared.block_fast(0..90, 0..90);
        for (exact, approx) in reference.iter().zip(fast.iter()) {
            assert_eq!(exact.is_finite(), approx.is_finite(), "{method}");
            if exact.is_finite() {
                assert!(
                    (exact - approx).abs() <= tolerance,
                    "{method}: {exact} {approx}"
                );
            }
        }
    }
}

#[test]
fn refined_top_k_and_pair_counts_equal_the_reference_kernel() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build()?;
    let genes_n = 90;
    let genes = (0..genes_n)
        .map(|gene| format!("g{gene}"))
        .collect::<Vec<_>>();
    for method in [
        CorrelationMethod::Pearson,
        CorrelationMethod::Spearman,
        CorrelationMethod::Bicor,
    ] {
        let prepared = Prepared::new(long_rows(genes_n, 301), method);
        let reference = prepared.block(0..genes_n, 0..genes_n);
        let expected_counts = super::super::edge_stats::PairCounts::new();
        for gene in 0..genes_n {
            for target in gene + 1..genes_n {
                expected_counts.add(reference[[gene, target]]);
            }
        }
        for (k, block) in [(1, 7), (6, 16), (25, 64)] {
            let counts = super::super::edge_stats::PairCounts::new();
            let path = temp.path().join(format!("{method}-{k}.tsv"));
            write(
                Target {
                    path: &path,
                    mode: &OutputMode::TopK { k },
                    budget: u64::MAX,
                },
                &genes,
                &prepared,
                block,
                &pool,
                Some(&counts),
                &|| Ok(()),
            )?;
            assert_eq!(
                counts.snapshot(),
                expected_counts.snapshot(),
                "{method} k={k}"
            );
            let mut observed = std::fs::read_to_string(&path)?
                .lines()
                .skip(1)
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let mut expected = Vec::new();
            for gene in 0..genes_n {
                let mut candidates = (0..genes_n)
                    .filter(|&target| target != gene && reference[[gene, target]].is_finite())
                    .map(|target| (reference[[gene, target]], target))
                    .collect::<Vec<_>>();
                candidates.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()).then(a.1.cmp(&b.1)));
                for (value, target) in candidates.into_iter().take(k) {
                    expected.push(format!("{}\t{}\t{value}", genes[gene], genes[target]));
                }
            }
            observed.sort();
            expected.sort();
            assert_eq!(observed, expected, "{method} k={k} block={block}");
        }
    }
    Ok(())
}
