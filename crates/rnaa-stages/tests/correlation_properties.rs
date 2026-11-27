//! Property tests of the correlation kernels on seeded random matrices,
//! including planted exact ties, duplicated rows and constant rows.
use nalgebra::DMatrix;
use proptest::prelude::*;
use rnaa_analysis::{
    correlation::{CorrelationMethod, Prepared},
    module_pca::standardized_module_score,
    residual::ResidualProjection,
};
use rnaa_runtime::Fence;

use crate::support::Lcg;

/// Rows with shared programmes; some duplicated, some constant, some with
/// values on a coarse grid so that exact ties occur.
fn matrix(seed: u64, genes: usize, samples: usize) -> Vec<Vec<f64>> {
    let mut rng = Lcg(seed);
    let base = (0..4)
        .map(|_| (0..samples).map(|_| rng.next()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut rows: Vec<Vec<f64>> = Vec::with_capacity(genes);
    for gene in 0..genes {
        let row = match gene % 9 {
            0 if gene > 0 => rows[rng.below(gene)].clone(),
            1 => vec![3.0; samples],
            2 => (0..samples).map(|_| (rng.next() * 4.0).floor()).collect(),
            _ => {
                let programme = &base[gene % base.len()];
                programme
                    .iter()
                    .map(|value| value + 0.3 * rng.next())
                    .collect()
            }
        };
        rows.push(row);
    }
    rows
}

// Hellcor's engine has no exact transpose guarantee. See the mincorr request
// in ADR 0002. Its threshold output is covered by the streaming writer tests.
const METHODS: [CorrelationMethod; 7] = [
    CorrelationMethod::Pearson,
    CorrelationMethod::Spearman,
    CorrelationMethod::Kendall,
    CorrelationMethod::Bicor,
    CorrelationMethod::GaussianRank,
    CorrelationMethod::Dcor,
    CorrelationMethod::Xi,
];

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn tiles_are_symmetric_bounded_and_have_unit_diagonals(
        seed in any::<u64>(), genes in 8_usize..=40, samples in 6_usize..=18,
    ) {
        let rows = matrix(seed, genes, samples);
        let constant = rows
            .iter()
            .map(|row| row.iter().all(|value| *value == row[0]))
            .collect::<Vec<_>>();
        for method in METHODS {
            let prepared = Prepared::new(rows.clone(), method, &Fence::never()).unwrap();
            let tile = prepared.block(0..genes, 0..genes).unwrap();
            for ((i, j), &a) in tile.indexed_iter() {
                let b = tile[[j, i]];
                prop_assert!(
                    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()),
                    "{method}: ({i},{j}) {a} != {b}"
                );
                if constant[i] || constant[j] {
                    prop_assert!(a.is_nan(), "{method}: constant row gives {a}");
                } else if i == j {
                    prop_assert_eq!(a, 1.0, "{}", method);
                } else {
                    prop_assert!((-1.0..=1.0).contains(&a), "{method}: {a}");
                }
            }
            // Tile shape does not change values.
            let part = prepared.block(2..genes - 1, 1..genes - 2).unwrap();
            for ((i, j), &a) in part.indexed_iter() {
                let b = tile[[i + 2, j + 1]];
                prop_assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "{method}");
            }
        }
    }

    #[test]
    fn tied_module_scores_have_the_canonical_sign_when_mean_expression_cancels(
        (samples, first) in (4_usize..=12).prop_flat_map(|n| (Just(n), 0..=n - 4)),
        amplitude in prop::array::uniform2(1_u16..=8192),
        rotation in 0_usize..4,
    ) {
        // Two orthogonal contrasts and their negatives have the same leading
        // eigenvalue and zero standardized average. The first sample axis
        // that overlaps the eigenspace picks the first contrast.
        let mut rows = vec![vec![0.0; samples]; 4];
        for (pair, value) in amplitude.map(f64::from).into_iter().enumerate() {
            let row = 2 * pair;
            let sample = first + row;
            rows[row][sample..sample + 2].copy_from_slice(&[value, -value]);
            rows[row + 1][sample..sample + 2].copy_from_slice(&[-value, value]);
        }
        rows.rotate_left(rotation);
        let score = standardized_module_score(&rows, &Fence::never()).unwrap();
        prop_assert_eq!(score.leading_multiplicity, 2);
        prop_assert_eq!(score.orientation, "first_maximal_sample_coordinate_positive");
        let magnitude = ((samples - 1) as f64 / 2.0).sqrt();
        let mut expected = vec![0.0; samples];
        expected[first..first + 2].copy_from_slice(&[magnitude, -magnitude]);
        for (value, expected) in score.values.iter().zip(expected) {
            prop_assert!((value - expected).abs() < 1e-9, "{value} vs {expected}");
        }
    }
}

#[test]
fn pearson_is_affine_invariant_and_spearman_monotone_invariant() {
    for seed in 1..=20 {
        let rows = matrix(seed, 30, 11);
        let mut affine = rows.clone();
        let mut monotone = rows.clone();
        for row in affine.iter_mut().step_by(2) {
            for value in row.iter_mut() {
                *value = 2.5 * *value + 7.0;
            }
        }
        for row in monotone.iter_mut().step_by(3) {
            for value in row.iter_mut() {
                *value = value.exp();
            }
        }
        let dense = |rows, method| {
            Prepared::new(rows, method, &Fence::never())
                .unwrap()
                .block(0..30, 0..30)
                .unwrap()
        };
        let reference = dense(rows.clone(), CorrelationMethod::Pearson);
        let scaled = dense(affine, CorrelationMethod::Pearson);
        let ranked = dense(rows, CorrelationMethod::Spearman);
        let monotone = dense(monotone, CorrelationMethod::Spearman);
        for (pair, (a, b)) in reference.iter().zip(scaled.iter()).enumerate() {
            assert!(
                (a.is_nan() && b.is_nan()) || (a - b).abs() < 1e-12,
                "seed {seed} Pearson pair {pair}: {a} vs {b}"
            );
        }
        for (pair, (a, b)) in ranked.iter().zip(monotone.iter()).enumerate() {
            assert!(
                a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()),
                "seed {seed} Spearman pair {pair}: {a} vs {b}"
            );
        }
    }
}

#[test]
fn residuals_are_orthogonal_to_the_design_and_idempotent() {
    for seed in 1..=20 {
        let samples = 12;
        let mut residuals = matrix(seed, 25, samples);
        let mut rng = Lcg(seed * 31);
        let design = DMatrix::from_fn(samples, 3, |row, column| match column {
            0 => 1.0,
            1 => (row % 2) as f64,
            _ => rng.next(),
        });
        let mut projection = ResidualProjection::new(&design).unwrap();
        for row in &mut residuals {
            projection.apply(row).unwrap();
        }
        for (gene, residual) in residuals.iter().enumerate() {
            for column in 0..3 {
                let dot = (0..samples)
                    .map(|sample| design[(sample, column)] * residual[sample])
                    .sum::<f64>();
                assert!(
                    dot.abs() < 1e-9,
                    "seed {seed} gene {gene} column {column}: {dot}"
                );
            }
            let mut reapplied = residual.clone();
            projection.apply(&mut reapplied).unwrap();
            for (a, b) in residual.iter().zip(reapplied) {
                assert!((a - b).abs() < 1e-9, "seed {seed}: not idempotent");
            }
        }
        // A redundant column makes the design rank deficient.
        let redundant = DMatrix::from_fn(samples, 4, |row, column| {
            if column == 3 {
                2.0 * design[(row, 1)]
            } else {
                design[(row, column)]
            }
        });
        assert!(ResidualProjection::new(&redundant).is_err());
    }
}

#[test]
fn module_scores_are_standardised() {
    for seed in 1..=20 {
        let rows = matrix(seed, 30, 10)
            .into_iter()
            .filter(|row| row.iter().any(|value| *value != row[0]))
            .collect::<Vec<_>>();
        let score = standardized_module_score(&rows, &Fence::never()).unwrap();
        let n = score.values.len() as f64;
        let mean = score.values.iter().sum::<f64>() / n;
        let variance = score.values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
        assert!(mean.abs() < 1e-9, "seed {seed}: mean {mean}");
        assert!(
            (variance - 1.0).abs() < 1e-9,
            "seed {seed}: variance {variance}"
        );
    }
}

#[test]
fn module_score_points_in_the_direction_of_a_shared_expression_profile() {
    for seed in 1..=20 {
        let mut rng = Lcg(seed);
        let profile = (0..12).map(|_| rng.next()).collect::<Vec<_>>();
        let rows = (0..8)
            .map(|i| {
                profile
                    .iter()
                    .map(|value| (i + 1) as f64 * value + i as f64)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let score = standardized_module_score(&rows, &Fence::never()).unwrap();
        let mean = profile.iter().sum::<f64>() / profile.len() as f64;
        let dot = profile
            .iter()
            .zip(&score.values)
            .map(|(value, pc)| (value - mean) * pc)
            .sum::<f64>();
        assert!(
            dot > 0.0,
            "seed {seed}: score points against the expression profile"
        );
    }
}
