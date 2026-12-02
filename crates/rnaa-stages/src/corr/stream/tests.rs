use super::*;
use crate::analysis_tables::TextTableReader;
use proptest::prelude::*;
use rnaa_formats::edge_h5::EdgePlan;
use rnaa_storage::model::CorrelationMethod;
use rnaa_storage::{
    ManifestArtifact,
    error::{Condition, condition},
};

fn read_edges(path: &Path) -> Result<Vec<(String, String, u64)>> {
    let fence = Fence::never();
    let input = ManifestArtifact::snapshot_checked("CORR_EDGES", path, &fence)?;
    let source = TextTableReader::open(&input, &fence)?;
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(source);
    assert_eq!(
        table.headers()?.iter().collect::<Vec<_>>(),
        ["gene_a", "gene_b", "r"]
    );
    let edges = table
        .deserialize::<(String, String, f64)>()
        .map(|row| row.map(|(source, target, value)| (source, target, value.to_bits())))
        .collect::<std::result::Result<_, _>>()?;
    table.into_inner().finish()?;
    Ok(edges)
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn threshold_matches_filtered_dense_output(
        rows in prop::collection::vec(prop::array::uniform6(-5_i16..=5), 3..12),
        cutoff in prop_oneof![Just(Some(0.0)), Just(Some(1.0)), (0.05_f64..0.95).prop_map(Some), Just(None)],
        boundary_offset in -1_i8..=1,
        block in 1_usize..8,
    ) {
        let temp = tempfile::tempdir().unwrap();
        let dense = temp.path().join("dense.h5");
        let threshold = temp.path().join("threshold.h5");
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let genes = (0..rows.len()).map(|i| format!("g{i}")).collect::<Vec<_>>();
        let mut values = rows.iter().map(|row| row.map(f64::from).to_vec()).collect::<Vec<_>>();
        values[1] = values[0].clone();
        for method in [
            CorrelationMethod::Pearson,
            CorrelationMethod::Spearman,
            CorrelationMethod::Kendall,
            CorrelationMethod::Bicor,
            CorrelationMethod::Hellcor,
        ] {
            let prepared = super::super::prepare_for_test(values.clone(), method);
            write(
                Target { path: &dense, mode: &OutputMode::Dense, budget: u64::MAX, edge_plan: None },
                &genes,
                &prepared,
                block,
                &pool,
                None,
                &Fence::never(),
            ).unwrap();
            let dense = rnaa_formats::matrix_h5::MatrixReader::open(
                std::fs::File::open(&dense).unwrap(), None, &Fence::never(),
            ).unwrap();
            let cutoff = cutoff.unwrap_or_else(|| {
                let boundary = dense.row_values(0, &Fence::never()).unwrap()[2].abs();
                if !boundary.is_finite() {
                    return 0.5;
                }
                match boundary_offset {
                    -1 => boundary.next_down().max(0.0),
                    1 => boundary.next_up().min(1.0),
                    _ => boundary,
                }
            });
            write(
                Target {
                    path: &threshold,
                    mode: &OutputMode::Threshold { min_abs_r: cutoff },
                    budget: u64::MAX,
                    edge_plan: Some(EdgePlan::new(64 * 1024).unwrap()),
                },
                &genes,
                &prepared,
                block,
                &pool,
                None,
                &Fence::never(),
            ).unwrap();
            let mut expected = Vec::new();
            for (i, gene) in genes.iter().enumerate() {
                let values = dense.row_values(i as u64, &Fence::never()).unwrap();
                for (target, value) in genes.iter().zip(&values).skip(i + 1) {
                    if value.is_finite() && value.abs() >= cutoff {
                        expected.push((gene.clone(), target.clone(), value.to_bits()));
                    }
                }
            }
            let observed = read_edges(&threshold).unwrap();
            prop_assert_eq!(observed, expected, "method {} cutoff {}", method, cutoff);
        }
    }

    #[test]
    fn kendall_keeps_ties_and_coefficients_under_increasing_transforms(
        rows in prop::collection::vec(prop::array::uniform6(-5_i16..=5), 3..12),
    ) {
        let n = rows.len();
        let values = rows.iter().map(|row| row.map(f64::from).to_vec()).collect::<Vec<_>>();
        let changed = values.iter().enumerate().map(|(i, row)| {
            row.iter().map(|value| value.powi(3) + i as f64).collect::<Vec<_>>()
        }).collect::<Vec<_>>();
    let before = super::super::prepare_for_test(values, CorrelationMethod::Kendall)
        .block(0..n, 0..n)
        .unwrap();
    let after = super::super::prepare_for_test(changed, CorrelationMethod::Kendall)
        .block(0..n, 0..n)
        .unwrap();
        for (before, after) in before.iter().zip(&after) {
            prop_assert!(before.to_bits() == after.to_bits() || (before.is_nan() && after.is_nan()));
        }
    }
}

#[test]
fn matrix_output_and_edge_statistics_scratch_respect_the_reserved_bytes() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("network");
    let genes = ["a\tquoted", "b\"quoted", "c"].map(str::to_owned);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let prepared = super::super::prepare_for_test(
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
        let estimate = super::super::CorrelationLimits::default().estimate_shape(
            super::super::limits::Shape {
                genes: genes.len(),
                samples: 3,
                max_id: 8,
                ..Default::default()
            },
            0,
            CorrelationMethod::Pearson,
            &mode,
            2,
        )?;
        let write_with_budget = |budget| -> Result<_> {
            let mut pairs = estimate
                .edge_scratch_bytes
                .map(|_| PairPValues::new(temp.path(), genes.len(), 1))
                .transpose()?;
            write(
                Target {
                    path: &path,
                    mode: &mode,
                    budget,
                    edge_plan: None,
                },
                &genes,
                &prepared,
                2,
                &pool,
                pairs.as_mut(),
                &Fence::never(),
            )
        };
        write_with_budget(u64::MAX)?;
        let expected = std::fs::read(&path)?;
        let bytes = expected.len() as u64;
        let limit = if matches!(mode, OutputMode::Dense) {
            use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan};
            MatrixPlan::from_labels(MatrixKind::DenseCorrelation, &genes, &genes, None)?
                .output_bytes
        } else {
            let scratch = estimate.edge_scratch_bytes.unwrap();
            assert_eq!(scratch, bytes);
            assert_eq!(
                estimate.disk_bytes()?,
                u64::try_from(estimate.output_bytes)? + scratch
            );
            scratch
        };
        assert!(bytes <= limit);
        write_with_budget(limit)?;
        assert_eq!(std::fs::read(&path)?, expected);
        let error = write_with_budget(limit - 1)
            .err()
            .expect("output exceeded limit");
        assert_eq!(
            condition(&error),
            Some(Condition::ResourceRefused),
            "{error:#}"
        );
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
    let path = temp.path().join("network.h5");
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let matrix = rnaa_formats::matrix::fixture::MatrixData {
        row_ids: vec!["a\tquoted".into(), "b\"quoted".into(), "c\nquoted".into()],
        col_ids: vec!["s1".into(), "s2".into(), "s3".into()],
        values: vec![
            vec![1.0, 2.0, 3.0],
            vec![3.0, 2.0, 1.0],
            vec![1.0, 3.0, 2.0],
        ],
    };
    rnaa_formats::matrix::fixture::write_matrix_tsv(&matrix_path, &matrix)?;
    let fence = &Fence::never();
    let source = rnaa_storage::ManifestArtifact::snapshot_checked("MATRIX", &matrix_path, fence)?;
    let prepared = super::super::prepare_for_test(matrix.values, CorrelationMethod::Pearson);
    for mode in [
        OutputMode::Dense,
        OutputMode::TopK { k: 2 },
        OutputMode::Threshold { min_abs_r: 0.0 },
    ] {
        use super::super::{CorrelationInput, CorrelationLimits, CorrelationPlan, CorrelationSpec};
        let estimate = CorrelationPlan::capture(
            CorrelationInput::Verified(&source),
            CorrelationLimits::default(),
            CorrelationSpec {
                method: CorrelationMethod::Pearson,
                output: &mode,
                threads: 1,
            },
            fence,
        )?
        .estimate();
        write(
            Target {
                path: &path,
                mode: &mode,
                budget: u64::try_from(estimate.output_bytes)?,
                edge_plan: estimate.edge_tsv_bytes.map(EdgePlan::new).transpose()?,
            },
            &matrix.row_ids,
            &prepared,
            2,
            &pool,
            None,
            &Fence::never(),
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
    let prepared = super::super::prepare_for_test(
        (0..8)
            .map(|i| vec![i as f64, (i + 1) as f64, (i + 2) as f64])
            .collect(),
        CorrelationMethod::Pearson,
    );
    use std::{
        sync::atomic::{AtomicUsize, Ordering::Relaxed},
        time::Duration,
    };
    let calls = AtomicUsize::new(0);
    let result = write(
        Target {
            path: &path,
            mode: &OutputMode::Dense,
            budget: u64::MAX,
            edge_plan: None,
        },
        &genes,
        &prepared,
        2,
        &pool,
        None,
        &Fence::with_interval(
            &|| {
                if calls.fetch_add(1, Relaxed) >= 4 {
                    return Err(Condition::Cancelled.with_message("cancelled between tiles"));
                }
                Ok(())
            },
            Duration::ZERO,
        ),
    );
    let error = result.err().expect("must cancel");
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    let file = std::fs::File::open(path)?;
    assert!(rnaa_formats::matrix_h5::MatrixReader::open(file, None, &Fence::never()).is_err());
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
        let prepared = super::super::prepare_for_test(long_rows(90, 301), method);
        let tolerance = prepared.approximation_tolerance();
        let reference = prepared.block(0..90, 0..90).unwrap();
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
fn top_k_and_all_pair_probabilities_equal_the_reference_kernel() -> Result<()> {
    use rnaa_analysis::correlation::statistics::p_value;
    let temp = tempfile::tempdir()?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build()?;
    for (genes_n, samples, method) in [
        (90, 301, CorrelationMethod::Pearson),
        (90, 301, CorrelationMethod::Spearman),
        (90, 301, CorrelationMethod::Bicor),
        (40, 8, CorrelationMethod::Kendall),
        (20, 8, CorrelationMethod::Hellcor),
    ] {
        let genes = (0..genes_n)
            .map(|gene| format!("g{gene}"))
            .collect::<Vec<_>>();
        let prepared = super::super::prepare_for_test(long_rows(genes_n, samples), method);
        let reference = prepared.block(0..genes_n, 0..genes_n)?;
        let df = samples - 2;
        let mut expected_probabilities = Vec::new();
        for gene in 0..genes_n {
            for target in gene + 1..genes_n {
                let p = p_value(reference[[gene, target]], df);
                if p.is_finite() {
                    expected_probabilities.push(p);
                }
            }
        }
        expected_probabilities.sort_unstable_by(|a, b| b.total_cmp(a));
        for (k, block, collect_pairs) in [
            (1, 1, false),
            (5, 4, false),
            (12, 64, false),
            (6, 16, true),
            (25, 64, true),
        ] {
            let mut pairs = collect_pairs
                .then(|| PairPValues::new(temp.path(), genes_n, df))
                .transpose()?;
            let path = temp.path().join(format!("{method}-{k}.h5"));
            let statistics = write(
                Target {
                    path: &path,
                    mode: &OutputMode::TopK { k },
                    budget: u64::MAX,
                    edge_plan: Some(EdgePlan::new(1024 * 1024)?),
                },
                &genes,
                &prepared,
                block,
                &pool,
                pairs.as_mut(),
                &Fence::never(),
            )?;
            let undefined = reference
                .indexed_iter()
                .filter(|((row, column), value)| {
                    *column >= row / block * block && !value.is_finite()
                })
                .count() as u64;
            assert_eq!(statistics.undefined_entries, undefined, "{method} k={k}");
            if let Some(pairs) = pairs {
                assert_eq!(
                    pairs.probabilities()?,
                    expected_probabilities,
                    "{method} k={k}"
                );
            }
            let mut observed = read_edges(&path)?;
            let mut expected = Vec::new();
            for gene in 0..genes_n {
                let mut candidates = (0..genes_n)
                    .filter(|&target| target != gene && reference[[gene, target]].is_finite())
                    .map(|target| (reference[[gene, target]], target))
                    .collect::<Vec<_>>();
                candidates.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()).then(a.1.cmp(&b.1)));
                for (value, target) in candidates.into_iter().take(k) {
                    expected.push((genes[gene].clone(), genes[target].clone(), value.to_bits()));
                }
            }
            observed.sort();
            expected.sort();
            assert_eq!(observed, expected, "{method} k={k} block={block}");
        }
    }
    Ok(())
}

#[test]
fn threshold_keeps_exact_probabilities_for_pairs_below_the_cutoff() -> Result<()> {
    use rnaa_analysis::correlation::statistics::p_value;
    let root = tempfile::tempdir()?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build()?;
    let rows = 90;
    let genes = (0..rows).map(|i| format!("g{i}")).collect::<Vec<_>>();
    for method in [CorrelationMethod::Pearson, CorrelationMethod::Spearman] {
        let prepared = super::super::prepare_for_test(long_rows(rows, 301), method);
        let reference = prepared.block(0..rows, 0..rows)?;
        let cutoff = reference[[0, 3]].abs();
        let mut expected = Vec::new();
        let mut expected_p = Vec::new();
        for ((row, column), &value) in reference.indexed_iter() {
            if column > row && value.is_finite() {
                expected_p.push(p_value(value, 299).to_bits());
                if value.abs() >= cutoff {
                    expected.push((genes[row].clone(), genes[column].clone(), value.to_bits()));
                }
            }
        }
        assert!(!expected.is_empty() && expected.len() < expected_p.len());
        expected_p.sort_unstable_by(|a, b| b.cmp(a));
        let path = root.path().join("threshold.h5");
        let mut pairs = PairPValues::new(root.path(), rows, 299)?;
        write(
            Target {
                path: &path,
                mode: &OutputMode::Threshold { min_abs_r: cutoff },
                budget: u64::MAX,
                edge_plan: Some(EdgePlan::new(1024 * 1024)?),
            },
            &genes,
            &prepared,
            7,
            &pool,
            Some(&mut pairs),
            &Fence::never(),
        )?;
        let observed = read_edges(&path)?;
        assert_eq!(observed, expected, "{method}");
        assert_eq!(
            pairs
                .probabilities()?
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>(),
            expected_p,
            "{method}"
        );
    }
    Ok(())
}
