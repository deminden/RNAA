//! Pair statistics for Pearson, Spearman and Gaussian-rank edge tables.
//!
//! Each written edge gets a two-sided p-value from the t distribution and a
//! Benjamini–Hochberg value computed over every defined unordered pair. Only
//! written p-values need to retain adjusted values after the descending sort.
mod runs;
use anyhow::{Context, Result};
use ndarray::{Array2, Axis};
use rayon::prelude::*;
use rnaa_analysis::correlation::statistics::EdgePValue;
use rnaa_storage::Fence;
use runs::{MERGE_BYTES, RUN_PAIRS, SortedPairs};
use std::{
    io::{BufReader, Read, Write},
    path::Path,
};

/// Upper bound on the bytes the two extra columns add to one edge record:
/// two tabs plus two shortest-round-trip scientific numbers.
pub(crate) const EXTRA_BYTES_PER_EDGE: u128 = 64;
pub(super) const SCRATCH_ROW_BYTES: usize = 32;

pub(super) fn pair_limit(genes: usize) -> u128 {
    let genes = genes as u128;
    genes * genes.saturating_sub(1) / 2
}

pub(super) fn estimates(genes: usize, edges: u128) -> (u128, u128) {
    let pairs = pair_limit(genes);
    let run = RUN_PAIRS as u128;
    // The retained edge probabilities grow geometrically before deduplication.
    let targets = edges * 2 * std::mem::size_of::<AdjustedP>() as u128;
    let mut memory = pairs.min(run) * 8 + targets;
    let mut disk = 0;
    if pairs > run {
        memory += MERGE_BYTES + pairs.div_ceil(run) * 8192;
        // Each merge can create a second copy before deleting its inputs.
        disk = pairs * 16;
    }
    (memory, disk)
}

/// Exact probabilities for defined pairs in the upper triangle of the matrix.
pub(super) struct PairPValues<'a> {
    sorted: SortedPairs<'a>,
    targets: Vec<AdjustedP>,
    df: usize,
    probability: EdgePValue,
    total: u64,
    limit: u64,
    written: u64,
}

impl<'a> PairPValues<'a> {
    pub(super) fn new(directory: &'a Path, genes: usize, df: usize) -> Result<Self> {
        let limit = u64::try_from(pair_limit(genes)).context("pair count exceeds accounting")?;
        Ok(Self {
            sorted: SortedPairs::new(directory, if df == 0 { 0 } else { limit }),
            targets: Vec::new(),
            df,
            probability: EdgePValue::new(df),
            total: 0,
            limit,
            written: 0,
        })
    }

    pub(super) fn write_edge(
        &mut self,
        output: &mut impl Write,
        source: usize,
        target: usize,
        r: f64,
    ) -> Result<()> {
        let p = self.probability.evaluate(r);
        let mut row = [0; SCRATCH_ROW_BYTES];
        for (field, word) in row.as_chunks_mut::<8>().0.iter_mut().zip([
            source as u64,
            target as u64,
            r.to_bits(),
            p.to_bits(),
        ]) {
            *field = word.to_le_bytes();
        }
        output.write_all(&row)?;
        self.written += 1;
        if self.df != 0 {
            self.targets.push(AdjustedP {
                key: probability_key(p),
                q: f64::NAN,
            });
        }
        Ok(())
    }

    pub(super) fn needs_exact_coefficients(&self) -> bool {
        self.df != 0
    }

    pub(super) fn add_tile(
        &mut self,
        tile: &mut Array2<f64>,
        first_row: usize,
        first_column: usize,
        pool: &rayon::ThreadPool,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let upper = |row: usize| (first_row + row + 1).saturating_sub(first_column);
        if self.df != 0 {
            pool.install(|| {
                tile.axis_iter_mut(Axis(0))
                    .into_par_iter()
                    .enumerate()
                    .try_for_each(|(row, mut values)| -> Result<()> {
                        fence.check()?;
                        for value in values
                            .iter_mut()
                            .skip(upper(row))
                            .filter(|value| value.is_finite())
                        {
                            *value = self.probability.evaluate(*value);
                            anyhow::ensure!(
                                (0.0..=1.0).contains(value),
                                "invalid correlation pair p-value"
                            );
                        }
                        Ok(())
                    })
            })?;
        }
        for (row, values) in tile.axis_iter(Axis(0)).enumerate() {
            fence.check()?;
            for &value in values
                .iter()
                .skip(upper(row))
                .filter(|value| value.is_finite())
            {
                self.push(value, fence)?;
            }
        }
        Ok(())
    }

    fn push(&mut self, value: f64, fence: &Fence<'_>) -> Result<()> {
        anyhow::ensure!(
            self.total < self.limit,
            "correlation pairs exceed the reserved count"
        );
        self.total += 1;
        if self.df != 0 {
            self.sorted.push(probability_key(value), fence)?;
        }
        Ok(())
    }

    #[cfg(test)]
    pub(super) fn probabilities(self) -> Result<Vec<f64>> {
        let mut probabilities = Vec::new();
        self.sorted.visit_descending(&Fence::never(), |key| {
            probabilities.push(f64::from_bits(key));
            Ok(())
        })?;
        Ok(probabilities)
    }
}

fn probability_key(p: f64) -> u64 {
    // The t calculation is nonnegative. Canonicalize signed zeros so they tie.
    p.abs().to_bits()
}

struct AdjustedP {
    key: u64,
    q: f64,
}

/// Settings recorded in the stage manifest.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Summary {
    pub degrees_of_freedom: usize,
    pub evaluated_pairs: u64,
    pub p_value: &'static str,
    pub q_value: &'static str,
}

/// Append exact q-values to the recorded edges in their original order.
pub(super) fn finish(
    scratch: &Path,
    output: impl Write,
    genes: &[String],
    mut pairs: PairPValues<'_>,
    fence: &Fence<'_>,
) -> Result<Summary> {
    fence.poll()?;
    let df = pairs.df;
    let evaluated_pairs = pairs.total;
    let written = pairs.written;
    let mut targets = std::mem::take(&mut pairs.targets);
    if df != 0 {
        targets.sort_unstable_by_key(|target| target.key);
        targets.dedup_by_key(|target| target.key);
        adjust(pairs, &mut targets, fence)?;
    }
    fence.poll()?;
    let mut writer = super::tsv_writer(output);
    writer.write_record(["gene_a", "gene_b", "r", "p_value", "q_value"])?;
    let mut reader = BufReader::with_capacity(64 * 1024, std::fs::File::open(scratch)?);
    let mut row = [0; SCRATCH_ROW_BYTES];
    let gene = |index: u64| -> Result<&str> {
        genes
            .get(usize::try_from(index)?)
            .map(String::as_str)
            .context("edge scratch gene index out of bounds")
    };
    for _ in 0..written {
        fence.check()?;
        reader
            .read_exact(&mut row)
            .context("incomplete edge scratch record")?;
        let (words, _) = row.as_chunks::<8>();
        let [source, target, r, p] = std::array::from_fn(|word| u64::from_le_bytes(words[word]));
        let (r, p) = (f64::from_bits(r), f64::from_bits(p));
        anyhow::ensure!(r.is_finite(), "invalid edge scratch coefficient");
        let q = if df == 0 {
            f64::NAN
        } else {
            let target = targets
                .binary_search_by_key(&probability_key(p), |target| target.key)
                .ok()
                .context("written edge is missing an adjusted p-value")?;
            targets[target].q
        };
        writer.write_record([
            gene(source)?,
            gene(target)?,
            &r.to_string(),
            &format!("{p:e}"),
            &format!("{q:e}"),
        ])?;
    }
    anyhow::ensure!(reader.read(&mut [0])? == 0, "edge scratch has extra bytes");
    writer.flush()?;
    fence.poll()?;
    Ok(Summary {
        degrees_of_freedom: df,
        evaluated_pairs,
        p_value: "two_sided_t_portable_v2",
        q_value: "benjamini_hochberg_all_evaluated_pairs_v2",
    })
}

fn adjust(pairs: PairPValues<'_>, targets: &mut [AdjustedP], fence: &Fence<'_>) -> Result<()> {
    let m = pairs.total as f64;
    let mut rank = pairs.total;
    let mut best = 1.0_f64;
    let mut previous = None;
    let mut pending = targets.iter_mut().rev().peekable();
    pairs.sorted.visit_descending(fence, |key| {
        if previous != Some(key) {
            // At the first occurrence of a tie, rank is the largest rank in
            // the tie. Subsequent occurrences cannot lower the running minimum.
            let p = f64::from_bits(key);
            best = best.min(p * m / rank as f64);
            if pending.peek().is_some_and(|target| target.key == key) {
                pending.next().expect("matched target").q = best;
            }
            previous = Some(key);
        }
        rank -= 1;
        Ok(())
    })?;
    anyhow::ensure!(
        rank == 0 && pending.next().is_none(),
        "evaluated pair probabilities do not cover the written correlations"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_analysis::correlation::statistics::p_value;

    #[test]
    fn q_values_include_unwritten_pairs_and_use_the_largest_tied_rank() -> Result<()> {
        let root = tempfile::tempdir()?;
        let fence = Fence::never();
        let mut pairs = PairPValues::new(root.path(), 5, 1)?;
        for p in [0.5, 0.0625, 0.03125, 1.0, 0.0625, -0.0, 0.5, 0.0625] {
            pairs.push(p, &fence)?;
        }
        // With eight tests, the unwritten 1/16 tie at rank five lowers the
        // q-value at rank two to 1/10. The 1/2 tie ends at rank seven.
        let expected = [(0.0, 0.0), (0.03125, 0.1), (0.5, 4.0 / 7.0), (1.0, 1.0)];
        let mut targets = expected.map(|(p, _)| AdjustedP {
            key: probability_key(p),
            q: f64::NAN,
        });
        adjust(pairs, &mut targets, &fence)?;
        assert_eq!(targets.map(|target| target.q), expected.map(|(_, q)| q));
        Ok(())
    }

    #[test]
    fn zero_degrees_of_freedom_still_counts_defined_unordered_pairs() -> Result<()> {
        let root = tempfile::tempdir()?;
        let scratch = root.path().join("edges.bin");
        let mut pairs = PairPValues::new(root.path(), 3, 0)?;
        pairs.write_edge(&mut std::fs::File::create(&scratch)?, 0, 1, -1.0)?;
        let mut tile = ndarray::arr2(&[
            [1.0, -1.0, f64::NAN],
            [-1.0, 1.0, f64::NAN],
            [f64::NAN, f64::NAN, f64::NAN],
        ]);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
        pairs.add_tile(&mut tile, 0, 0, &pool, &Fence::never())?;
        let mut output = Vec::new();
        let genes = ["a".into(), "b".into(), "c".into()];
        let summary = finish(&scratch, &mut output, &genes, pairs, &Fence::never())?;
        assert_eq!(summary.evaluated_pairs, 1);
        let [row]: [csv::StringRecord; 1] = read_edges(&output)?.try_into().unwrap();
        assert_eq!((&row[0], &row[1], row[2].parse::<f64>()?), ("a", "b", -1.0));
        assert!(row[3].parse::<f64>()?.is_nan() && row[4].parse::<f64>()?.is_nan());
        Ok(())
    }

    #[test]
    fn edge_probabilities_match_with_memory_disk_and_multi_level_merge() -> Result<()> {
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
        all.extend([0.95, 0.95, -0.95, 0.5, 0.5, 0.500_000_01, 1.0, -1.0, 0.0]);
        let memory = adjusted_edges(&all, df, all.len())?;
        for run_pairs in [1023, 127] {
            assert_eq!(adjusted_edges(&all, df, run_pairs)?, memory);
        }
        let mut ordered = memory;
        ordered.sort_unstable_by_key(|&(p, _)| p);
        assert!(ordered.windows(2).all(|pair| {
            let [(p1, q1), (p2, q2)] = [pair[0], pair[1]];
            q1 <= q2 && (p1 != p2 || q1 == q2)
        }));
        Ok(())
    }

    fn read_edges(output: &[u8]) -> Result<Vec<csv::StringRecord>> {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(output);
        assert_eq!(
            reader.headers()?.iter().collect::<Vec<_>>(),
            ["gene_a", "gene_b", "r", "p_value", "q_value"]
        );
        Ok(reader.records().collect::<std::result::Result<_, _>>()?)
    }

    fn adjusted_edges(all: &[f64], df: usize, run_pairs: usize) -> Result<Vec<(u64, u64)>> {
        // Write every third pair and every |r| >= 0.9.
        let written: Vec<usize> = (0..all.len())
            .filter(|&i| i % 3 == 0 || all[i].abs() >= 0.9)
            .collect();
        let root = tempfile::tempdir()?;
        let scratch = root.path().join("scratch.bin");
        let mut pairs = PairPValues::new(root.path(), 101, df)?;
        pairs.sorted = SortedPairs::with_run_pairs(root.path(), run_pairs);
        for &r in all {
            pairs.push(p_value(r, df), &Fence::never())?;
        }
        let genes = (0..all.len())
            .flat_map(|i| [format!("a{i}"), format!("b{i}")])
            .collect::<Vec<_>>();
        let mut table = std::fs::File::create(&scratch)?;
        for &i in &written {
            pairs.write_edge(&mut table, 2 * i, 2 * i + 1, all[i])?;
        }
        drop(table);
        let mut output = Vec::new();
        let summary = finish(&scratch, &mut output, &genes, pairs, &Fence::never())?;
        assert_eq!(summary.evaluated_pairs, all.len() as u64);
        let records = read_edges(&output)?;
        assert_eq!(records.len(), written.len());
        let mut probabilities = Vec::new();
        for (record, &i) in records.iter().zip(&written) {
            assert_eq!(
                (&record[0], &record[1]),
                (format!("a{i}").as_str(), format!("b{i}").as_str())
            );
            assert_eq!(record[2].parse::<f64>()?.to_bits(), all[i].to_bits());
            let p: f64 = record[3].parse()?;
            let q: f64 = record[4].parse()?;
            assert_eq!(p, p_value(all[i], df));
            assert!((p..=1.0).contains(&q), "pair {i}: p={p}, q={q}");
            probabilities.push((p.to_bits(), q.to_bits()));
        }
        assert_eq!(std::fs::read_dir(root.path())?.count(), 1);
        Ok(probabilities)
    }
}
