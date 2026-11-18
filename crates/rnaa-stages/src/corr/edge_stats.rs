//! Pair statistics for Pearson and Spearman edge tables.
//!
//! Each written edge gets a two-sided p-value from the t distribution and a
//! Benjamini–Hochberg value computed over every evaluated (finite) unordered
//! pair in the run, not only the written ones. Memory stays bounded: all pairs
//! are counted in a fixed histogram of |r|, and the written edges are re-read
//! from a scratch copy of the table once the counts are complete.
//!
//! The BH value is exact up to pairs that fall in the same 2^-20-wide |r| bin
//! as a written edge but were not written; those are not counted towards its
//! rank (this includes exact ties with a written value), which can only make
//! the reported value larger (conservative). For
//! every written edge, `q_value >= ` the exact BH value, and the values are
//! monotone in the p-value.
use anyhow::{Context, Result, bail};
use rnaa_core::model::{CorrelationMethod, OutputMode};
use std::{
    io::Write,
    sync::atomic::{AtomicU64, Ordering},
};

/// Histogram resolution over |r| in [0, 1].
pub(crate) const BINS: usize = 1 << 20;
/// Memory held by the histogram and the finishing pass: at its peak the
/// shared atomic bins, their loaded copy, `above`, `largest` and `floor`
/// (five arrays of `BINS` eight-byte values; calibrated in Phase 6).
pub(crate) const WORKING_BYTES: u128 = (BINS as u128) * 8 * 5;
/// Upper bound on the bytes the two extra columns add to one edge record:
/// two tabs plus two shortest-round-trip scientific numbers.
pub(crate) const EXTRA_BYTES_PER_EDGE: u128 = 64;

/// Whether a correlation run writes p- and q-value columns.
pub fn applies(method: CorrelationMethod, mode: &OutputMode) -> bool {
    matches!(
        method,
        CorrelationMethod::Pearson | CorrelationMethod::Spearman
    ) && !matches!(mode, OutputMode::Dense)
}

/// Degrees of freedom of the correlation t statistic for `samples` columns.
///
/// Without adjustment this is `n - 2`. After residualisation the correlation
/// of residuals is a partial correlation: Pearson re-centres each row, so the
/// constant is always part of the removed space, and the degrees of freedom
/// are `n - 1 - rank([1, X])` (equal to `n - 2 - q` for an intercept model
/// with `q` further independent columns).
pub fn degrees_of_freedom(
    samples: usize,
    design: Option<&crate::design::DesignContract>,
) -> Result<usize> {
    let removed = match design {
        None => 1,
        Some(design) => {
            let columns = design.coefficient_names.len();
            if design.samples.len() != samples || design.matrix.len() != samples * columns {
                bail!("adjustment design does not match the correlation matrix samples");
            }
            let mut augmented = nalgebra::DMatrix::from_element(samples, columns + 1, 1.0);
            for row in 0..samples {
                for column in 0..columns {
                    augmented[(row, column + 1)] = design.matrix[row * columns + column];
                }
            }
            numerical_rank(&augmented)
        }
    };
    // Zero leaves p-values undefined (written as NaN) rather than failing a
    // correlation that is otherwise allowed, such as two samples.
    Ok(samples.saturating_sub(removed + 1))
}

/// Degrees of freedom for a residualised correlation run, from the frozen
/// adjustment design (`model_design.json`) the matrix was residualised with.
pub fn correlation_degrees_of_freedom(design: &std::path::Path) -> Result<usize> {
    let bytes =
        std::fs::read(design).with_context(|| format!("failed to read {}", design.display()))?;
    let design: crate::design::DesignContract = serde_json::from_slice(&bytes)
        .with_context(|| format!("invalid adjustment design {}", design.display()))?;
    degrees_of_freedom(design.samples.len(), Some(&design))
}

fn numerical_rank(matrix: &nalgebra::DMatrix<f64>) -> usize {
    let singular = matrix.clone().svd(false, false).singular_values;
    let tolerance = singular.iter().copied().fold(0.0_f64, f64::max)
        * (matrix.nrows().max(matrix.ncols()) as f64)
        * f64::EPSILON
        * 100.0;
    singular.iter().filter(|value| **value > tolerance).count()
}

/// Two-sided p-value of `r` under H0: rho = 0 with `df` degrees of freedom
/// (NaN when `df` is zero or `r` is undefined).
///
/// `P(|T| >= |t|) = I_x(df/2, 1/2)` with `x = df / (df + t^2) = 1 - r^2`,
/// which keeps full relative precision for very small p-values.
pub fn p_value(r: f64, df: usize) -> f64 {
    if !r.is_finite() || df == 0 {
        return f64::NAN;
    }
    let x = (1.0 - r * r).clamp(0.0, 1.0);
    if x == 0.0 {
        return 0.0;
    }
    statrs::function::beta::beta_reg(df as f64 / 2.0, 0.5, x)
}

pub(super) fn bin(value: f64) -> usize {
    ((value.abs() * BINS as f64) as usize).min(BINS - 1)
}

/// Counts of every evaluated unordered pair by |r| bin.
pub(crate) struct PairCounts {
    bins: Vec<AtomicU64>,
}

impl PairCounts {
    pub(crate) fn new() -> Self {
        Self {
            bins: (0..BINS).map(|_| AtomicU64::new(0)).collect(),
        }
    }
    /// Count one unordered pair; undefined values are not evaluated pairs.
    pub(crate) fn add(&self, value: f64) {
        if value.is_finite() {
            self.bins[bin(value)].fetch_add(1, Ordering::Relaxed);
        }
    }
    #[cfg(test)]
    pub(crate) fn snapshot(&self) -> Vec<u64> {
        self.bins
            .iter()
            .map(|bin| bin.load(Ordering::Relaxed))
            .collect()
    }
    #[cfg(test)]
    pub(crate) fn total(&self) -> u64 {
        self.bins
            .iter()
            .map(|bin| bin.load(Ordering::Relaxed))
            .sum()
    }
}

/// Settings recorded in the stage manifest.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Summary {
    pub degrees_of_freedom: usize,
    pub evaluated_pairs: u64,
    pub p_value: &'static str,
    pub q_value: &'static str,
}

/// Re-read the scratch edge table and write the final table with `p_value`
/// and `q_value` columns appended.
pub(crate) fn finish(
    scratch: &std::path::Path,
    output: impl Write,
    counts: &PairCounts,
    df: usize,
    check: &impl Fn() -> Result<()>,
) -> Result<Summary> {
    let counts: Vec<u64> = counts
        .bins
        .iter()
        .map(|bin| bin.load(Ordering::Relaxed))
        .collect();
    let m = counts.iter().sum::<u64>();
    // above[b]: pairs in bins strictly higher than b.
    let mut above = vec![0_u64; BINS];
    let mut running = 0_u64;
    for b in (0..BINS).rev() {
        above[b] = running;
        running += counts[b];
    }
    // Largest written |r| per bin, from a first read of the scratch table.
    let mut largest = vec![f64::NAN; BINS];
    for_each_edge(scratch, check, |_, r| {
        let b = bin(r);
        if largest[b].is_nan() || r.abs() > largest[b] {
            largest[b] = r.abs();
        }
        Ok(())
    })?;
    // floor[b]: smallest BH bound attained by an actual pair in a bin strictly
    // below b. A bin's smallest member has rank exactly above + count and a
    // p-value no larger than at the bin's lower edge; a written value u has
    // rank at least above + 1.
    let m_f = m as f64;
    let mut floor = vec![f64::INFINITY; BINS];
    let mut best = f64::INFINITY;
    for b in 0..BINS {
        floor[b] = best;
        if counts[b] > 0 {
            let lower = b as f64 / BINS as f64;
            best = best.min(m_f * p_value(lower, df) / (above[b] + counts[b]) as f64);
        }
        if !largest[b].is_nan() {
            best = best.min(m_f * p_value(largest[b], df) / (above[b] + 1) as f64);
        }
    }
    drop(largest);
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(output);
    writer.write_record(["gene_a", "gene_b", "r", "p_value", "q_value"])?;
    for_each_edge(scratch, check, |record, r| {
        let b = bin(r);
        let p = p_value(r, df);
        let own = m_f * p / (above[b] + 1) as f64;
        let q = if p.is_nan() {
            f64::NAN
        } else {
            own.min(floor[b]).min(1.0)
        };
        writer.write_record([
            &record[0],
            &record[1],
            &record[2],
            &format!("{p:e}"),
            &format!("{q:e}"),
        ])?;
        Ok(())
    })?;
    writer.flush()?;
    Ok(Summary {
        degrees_of_freedom: df,
        evaluated_pairs: m,
        p_value: "two_sided_t_v1",
        q_value: "benjamini_hochberg_all_evaluated_pairs_histogram_upper_bound_v1",
    })
}

fn for_each_edge(
    scratch: &std::path::Path,
    check: &impl Fn() -> Result<()>,
    mut visit: impl FnMut(&csv::StringRecord, f64) -> Result<()>,
) -> Result<()> {
    let file = std::fs::File::open(scratch)?;
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(std::io::BufReader::new(file));
    let mut record = csv::StringRecord::new();
    let mut index = 0_u64;
    while reader.read_record(&mut record)? {
        if index.is_multiple_of(4096) {
            check()?;
        }
        index += 1;
        let r: f64 = record
            .get(2)
            .context("edge record without a coefficient")?
            .parse()
            .context("edge coefficient is not a number")?;
        visit(&record, r)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reference BH over an explicit list of p-values (R's `p.adjust`).
    fn bh(p: &[f64]) -> Vec<f64> {
        let m = p.len();
        let mut order: Vec<usize> = (0..m).collect();
        order.sort_by(|&a, &b| p[b].total_cmp(&p[a]));
        let mut q = vec![0.0; m];
        let mut best = f64::INFINITY;
        for (position, &index) in order.iter().enumerate() {
            let rank = m - position;
            best = best.min(p[index] * m as f64 / rank as f64).min(1.0);
            q[index] = best;
        }
        q
    }

    #[test]
    fn p_values_match_closed_forms() {
        // df = 1: the t distribution is Cauchy, P(|T| >= t) = 1 - 2 atan(t) / pi.
        for r in [0.1_f64, 0.5, 0.9, -0.7] {
            let t = r.abs() / (1.0 - r * r).sqrt();
            let expected = 1.0 - 2.0 * t.atan() / std::f64::consts::PI;
            assert!((p_value(r, 1) - expected).abs() < 1e-12, "{r}");
        }
        // df = 2: P(|T| >= t) = 1 - t / sqrt(2 + t^2).
        for r in [0.2_f64, 0.6, -0.95] {
            let t = r.abs() * (2.0 / (1.0 - r * r)).sqrt();
            let expected = 1.0 - t / (2.0 + t * t).sqrt();
            assert!((p_value(r, 2) - expected).abs() < 1e-12, "{r}");
        }
        assert_eq!(p_value(1.0, 10), 0.0);
        assert_eq!(p_value(0.0, 10), 1.0);
        assert!(p_value(f64::NAN, 10).is_nan());
    }

    #[test]
    fn degrees_of_freedom_follow_the_removed_space() -> Result<()> {
        assert_eq!(degrees_of_freedom(10, None)?, 8);
        let design = |names: &[&str], matrix: Vec<f64>| crate::design::DesignContract {
            schema_version: 1,
            formula: String::new(),
            purpose: crate::design::Purpose::Correlation,
            samples: (0..6).map(|i| format!("S{i}")).collect(),
            metadata: rnaa_core::metadata::FrozenMetadata {
                schema: Default::default(),
                columns: Default::default(),
            },
            coefficient_names: names.iter().map(|name| name.to_string()).collect(),
            matrix,
            offsets: Vec::new(),
            factor_references: Default::default(),
            rank: names.len(),
            residual_degrees_of_freedom: 6 - names.len(),
            contrasts: Vec::new(),
        };
        // Intercept plus one covariate: n - 3.
        let with_intercept = design(
            &["(Intercept)", "x"],
            (0..6).flat_map(|i| [1.0, i as f64]).collect(),
        );
        assert_eq!(degrees_of_freedom(6, Some(&with_intercept))?, 3);
        // Full dummy coding without an intercept spans the constant: also n - 3.
        let cell_means = design(
            &["A", "B"],
            (0..6)
                .flat_map(|i| if i < 3 { [1.0, 0.0] } else { [0.0, 1.0] })
                .collect(),
        );
        assert_eq!(degrees_of_freedom(6, Some(&cell_means))?, 3);
        assert_eq!(degrees_of_freedom(2, None)?, 0);
        assert!(p_value(0.5, 0).is_nan());
        Ok(())
    }

    #[test]
    fn q_values_bound_exact_bh_over_all_pairs_and_are_monotone() -> Result<()> {
        let df = 18;
        // Deterministic pseudo-random coefficients, plus planted ties.
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut all = Vec::new();
        for _ in 0..5000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            all.push((unit * 2.0 - 1.0).powi(3));
        }
        all.extend([0.95, 0.95, -0.95, 0.5, 0.5]);
        let counts = PairCounts::new();
        for &r in &all {
            counts.add(r);
        }
        counts.add(f64::NAN);
        assert_eq!(counts.total(), all.len() as u64);
        // Write every third pair and every |r| >= 0.9.
        let written: Vec<usize> = (0..all.len())
            .filter(|&i| i % 3 == 0 || all[i].abs() >= 0.9)
            .collect();
        let root = tempfile::tempdir()?;
        let scratch = root.path().join("scratch.tsv");
        let mut table = String::from("gene_a\tgene_b\tr\n");
        for &i in &written {
            table.push_str(&format!("a{i}\tb{i}\t{}\n", all[i]));
        }
        std::fs::write(&scratch, table)?;
        let mut output = Vec::new();
        let summary = finish(&scratch, &mut output, &counts, df, &|| Ok(()))?;
        assert_eq!(summary.evaluated_pairs, all.len() as u64);
        let exact = bh(&all.iter().map(|&r| p_value(r, df)).collect::<Vec<_>>());
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(output.as_slice());
        assert_eq!(
            reader.headers()?.iter().collect::<Vec<_>>(),
            ["gene_a", "gene_b", "r", "p_value", "q_value"]
        );
        let mut rows = Vec::new();
        for (record, &i) in reader.records().zip(&written) {
            let record = record?;
            let p: f64 = record[3].parse()?;
            let q: f64 = record[4].parse()?;
            assert_eq!(p, p_value(all[i], df));
            assert!(q >= exact[i] * (1.0 - 1e-12), "q below exact BH");
            // Away from exact ties (whose other members count towards the rank
            // only through the histogram), 5,005 pairs over 2^20 bins rarely
            // share a bin, so the bound is tight.
            let tied = all
                .iter()
                .enumerate()
                .any(|(j, r)| j != i && r.abs() == all[i].abs());
            if !tied {
                assert!(q <= exact[i] * 1.01 + 1e-15, "{q} vs {}", exact[i]);
            }
            rows.push((p, q));
        }
        assert_eq!(rows.len(), written.len());
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert!(rows.windows(2).all(|pair| pair[0].1 <= pair[1].1));
        Ok(())
    }
}
