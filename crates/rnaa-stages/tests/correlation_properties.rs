//! Property tests of the correlation kernels on seeded random matrices,
//! including planted exact ties, duplicated rows and constant rows.
//! Each property runs over many generated cases; a failure reports its seed.
use nalgebra::DMatrix;
use rnaa_core::model::CorrelationMethod;
use rnaa_stages::corr::{kernels, standardized_module_score};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() * n as f64) as usize % n
    }
}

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

const DOT: [CorrelationMethod; 3] = [
    CorrelationMethod::Pearson,
    CorrelationMethod::Spearman,
    CorrelationMethod::Bicor,
];

#[test]
fn tiles_are_symmetric_bounded_and_have_unit_diagonals() {
    for seed in 1..=20 {
        let rows = matrix(seed, 40, 9);
        let constant = rows
            .iter()
            .map(|row| row.iter().all(|value| *value == row[0]))
            .collect::<Vec<_>>();
        for method in DOT {
            let prepared = kernels::prepare(rows.clone(), method);
            let tile = kernels::tile(&prepared, 0..40, 0..40);
            for i in 0..40 {
                for j in 0..40 {
                    let (a, b) = (tile[[i, j]], tile[[j, i]]);
                    assert!(
                        a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()),
                        "seed {seed} {method}: ({i},{j}) {a} != {b}"
                    );
                    if constant[i] || constant[j] {
                        assert!(a.is_nan(), "seed {seed} {method}: constant row gives {a}");
                    } else if i == j {
                        assert_eq!(a, 1.0, "seed {seed} {method}");
                    } else {
                        assert!((-1.0..=1.0).contains(&a), "seed {seed} {method}: {a}");
                    }
                }
            }
            // Tile shape does not change values.
            let part = kernels::tile(&prepared, 7..19, 3..31);
            for i in 0..12 {
                for j in 0..28 {
                    let (a, b) = (part[[i, j]], tile[[7 + i, 3 + j]]);
                    assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()));
                }
            }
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
        let reference = kernels::tile(
            &kernels::prepare(rows.clone(), CorrelationMethod::Pearson),
            0..30,
            0..30,
        );
        let scaled = kernels::tile(
            &kernels::prepare(affine, CorrelationMethod::Pearson),
            0..30,
            0..30,
        );
        let ranked = kernels::tile(
            &kernels::prepare(rows, CorrelationMethod::Spearman),
            0..30,
            0..30,
        );
        let monotone = kernels::tile(
            &kernels::prepare(monotone, CorrelationMethod::Spearman),
            0..30,
            0..30,
        );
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
fn streamed_top_k_equals_top_k_of_the_dense_matrix() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let root = tempfile::tempdir().unwrap();
    for seed in 1..=12 {
        let genes = 37 + seed as usize;
        let rows = matrix(seed, genes, 8);
        for method in DOT.into_iter().chain([CorrelationMethod::Kendall]) {
            let prepared = kernels::prepare(rows.clone(), method);
            let dense = kernels::tile(&prepared, 0..genes, 0..genes);
            for (k, block) in [(1, 1), (5, 4), (12, 64)] {
                let path = root.path().join(format!("{seed}-{method}-{k}.tsv"));
                kernels::top_k(&prepared, k, block, &path, &pool).unwrap();
                let written = std::fs::read_to_string(&path).unwrap();
                let mut observed = written
                    .lines()
                    .skip(1)
                    .map(|line| {
                        let fields = line.split('\t').collect::<Vec<_>>();
                        (
                            fields[0].to_owned(),
                            fields[1].to_owned(),
                            fields[2].to_owned(),
                        )
                    })
                    .collect::<Vec<_>>();
                let mut expected = Vec::new();
                for gene in 0..genes {
                    let mut candidates = (0..genes)
                        .filter(|&target| target != gene && dense[[gene, target]].is_finite())
                        .map(|target| (dense[[gene, target]], target))
                        .collect::<Vec<_>>();
                    candidates.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()).then(a.1.cmp(&b.1)));
                    for (value, target) in candidates.into_iter().take(k) {
                        expected.push((
                            format!("G{gene:06}"),
                            format!("G{target:06}"),
                            value.to_string(),
                        ));
                    }
                }
                observed.sort();
                expected.sort();
                assert_eq!(
                    observed, expected,
                    "seed {seed} {method} k={k} block={block}"
                );
            }
        }
    }
}

#[test]
fn residuals_are_orthogonal_to_the_design_and_idempotent() {
    for seed in 1..=20 {
        let samples = 12;
        let rows = matrix(seed, 25, samples);
        let mut rng = Lcg(seed * 31);
        let design = DMatrix::from_fn(samples, 3, |row, column| match column {
            0 => 1.0,
            1 => (row % 2) as f64,
            _ => rng.next(),
        });
        let residuals = kernels::residualize(&rows, &design).unwrap();
        let again = kernels::residualize(&residuals, &design).unwrap();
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
            for (a, b) in residual.iter().zip(&again[gene]) {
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
        assert!(kernels::residualize(&rows, &redundant).is_err());
    }
}

#[test]
fn module_scores_are_standardised() {
    for seed in 1..=20 {
        let rows = matrix(seed, 30, 10)
            .into_iter()
            .filter(|row| row.iter().any(|value| *value != row[0]))
            .collect::<Vec<_>>();
        let score = standardized_module_score(&rows).unwrap();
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
