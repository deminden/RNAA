//! Property tests of transcript-to-gene import on seeded random abundance
//! tables: gene counts are the rounded sums of mapped transcript counts,
//! results do not depend on transcript row order or sample order, and the
//! scaled modes keep each library's mapped total within rounding.
use rnaa_stages::tximport::{ImportedCounts, QuantifiedSample, import_kallisto_abundances};
use rnaa_storage::{Fence, ManifestArtifact};
use std::{collections::BTreeMap, path::Path};

use crate::support::Lcg;

/// One transcript row: id, length, effective length, estimated count, TPM.
type Row = (String, u32, f64, f64, f64);

/// Values are multiples of 1/8 (counts, TPM) or integers (lengths), so every
/// sum is exact in any order and order-invariance can be asserted exactly.
fn sample(rng: &mut Lcg, transcripts: usize) -> Vec<Row> {
    (0..transcripts)
        .map(|t| {
            let length = 300 + rng.below(2000) as u32;
            let effective = f64::from(length) - 150.0;
            let zero = rng.below(5) == 0;
            let count = if zero {
                0.0
            } else {
                rng.below(8000) as f64 / 8.0
            };
            let tpm = if zero {
                0.0
            } else {
                rng.below(4000) as f64 / 8.0
            };
            (format!("T{t:04}"), length, effective, count, tpm)
        })
        .collect()
}

fn write_sample(path: &Path, rows: &[Row]) {
    let mut text = String::from("target_id\tlength\teff_length\test_counts\ttpm\n");
    for (id, length, effective, count, tpm) in rows {
        text.push_str(&format!("{id}\t{length}\t{effective}\t{count}\t{tpm}\n"));
    }
    std::fs::write(path, text).unwrap();
}

/// Transcripts map to genes in groups of 1–4; every ninth is unmapped.
fn mapping(path: &Path, transcripts: usize) -> BTreeMap<String, String> {
    let mut map = BTreeMap::new();
    let mut text = String::from("transcript_id\tgene_id\n");
    for t in 0..transcripts {
        if t % 9 == 8 {
            continue;
        }
        let gene = format!("G{:03}", t / 3 + t % 2);
        text.push_str(&format!("T{t:04}\t{gene}\n"));
        map.insert(format!("T{t:04}"), gene);
    }
    std::fs::write(path, text).unwrap();
    map
}

/// Counts indexed by (gene, sample id), independent of either order.
fn by_name(imported: &ImportedCounts) -> BTreeMap<(String, String), u32> {
    let samples = imported.sample_ids.len();
    let mut table = BTreeMap::new();
    for (g, gene) in imported.gene_ids.iter().enumerate() {
        for (s, sample) in imported.sample_ids.iter().enumerate() {
            table.insert(
                (gene.clone(), sample.clone()),
                imported.counts[g * samples + s],
            );
        }
    }
    table
}

const MODES: [&str; 3] = ["no", "scaledTPM", "lengthScaledTPM"];

struct Case {
    _root: tempfile::TempDir,
    tx2gene: ManifestArtifact,
    map: BTreeMap<String, String>,
    tables: Vec<Vec<Row>>,
    dir: std::path::PathBuf,
}

fn case(seed: u64) -> Case {
    let root = tempfile::tempdir().unwrap();
    let mut rng = Lcg(seed);
    let transcripts = 40 + rng.below(40);
    let samples = 2 + rng.below(4);
    let tx2gene = root.path().join("tx2gene.tsv");
    let map = mapping(&tx2gene, transcripts);
    let tables = (0..samples)
        .map(|_| sample(&mut rng, transcripts))
        .collect();
    let dir = root.path().to_path_buf();
    Case {
        _root: root,
        tx2gene: ManifestArtifact::snapshot("TX2GENE", &tx2gene).unwrap(),
        map,
        tables,
        dir,
    }
}

impl Case {
    /// Write each sample (rows permuted by `shuffle`) and import in `order`.
    fn import(&self, mode: &str, order: &[usize], shuffle: Option<u64>) -> ImportedCounts {
        let inputs = order
            .iter()
            .map(|&s| {
                let mut rows = self.tables[s].clone();
                if let Some(seed) = shuffle {
                    let mut rng = Lcg(seed + s as u64);
                    for i in (1..rows.len()).rev() {
                        rows.swap(i, rng.below(i + 1));
                    }
                }
                let path = self.dir.join(format!("S{s}-{}.tsv", shuffle.unwrap_or(0)));
                write_sample(&path, &rows);
                QuantifiedSample::single(
                    format!("S{s}"),
                    ManifestArtifact::snapshot("ABUNDANCE", &path).unwrap(),
                )
            })
            .collect::<Vec<_>>();
        import_kallisto_abundances(
            &inputs,
            &self.tx2gene,
            mode.parse().unwrap(),
            &Fence::never(),
        )
        .unwrap()
    }
}

#[test]
fn no_mode_counts_are_rounded_sums_of_mapped_transcript_counts() {
    for seed in 1..=15 {
        let case = case(seed);
        let order = (0..case.tables.len()).collect::<Vec<_>>();
        let observed = by_name(&case.import("no", &order, None));
        let mut expected = BTreeMap::<(String, String), f64>::new();
        for (s, rows) in case.tables.iter().enumerate() {
            for (id, _, _, count, _) in rows {
                if let Some(gene) = case.map.get(id) {
                    *expected.entry((gene.clone(), format!("S{s}"))).or_default() += count;
                }
            }
        }
        assert_eq!(observed.len(), expected.len(), "seed {seed}");
        for (key, sum) in expected {
            assert_eq!(
                observed[&key],
                sum.round_ties_even() as u32,
                "seed {seed} {key:?}"
            );
        }
    }
}

#[test]
fn results_do_not_depend_on_transcript_row_order() {
    for seed in 1..=15 {
        let case = case(seed);
        let order = (0..case.tables.len()).collect::<Vec<_>>();
        for mode in MODES {
            let reference = case.import(mode, &order, None);
            let shuffled = case.import(mode, &order, Some(seed * 97));
            assert_eq!(
                by_name(&reference),
                by_name(&shuffled),
                "seed {seed} {mode}"
            );
            assert_eq!(
                reference.normalization_factors.is_some(),
                shuffled.normalization_factors.is_some()
            );
        }
    }
}

#[test]
fn counts_do_not_depend_on_sample_order() {
    for seed in 1..=15 {
        let case = case(seed);
        let forward = (0..case.tables.len()).collect::<Vec<_>>();
        let reverse = forward.iter().rev().copied().collect::<Vec<_>>();
        for mode in MODES {
            let a = by_name(&case.import(mode, &forward, None));
            let b = by_name(&case.import(mode, &reverse, None));
            for (key, &count) in &a {
                // Average lengths are sums of quotients over samples, so the
                // length-scaled mode may move a value across a rounding edge.
                let tolerance = u32::from(mode == "lengthScaledTPM");
                assert!(
                    count.abs_diff(b[key]) <= tolerance,
                    "seed {seed} {mode} {key:?}: {count} vs {}",
                    b[key]
                );
            }
        }
    }
}

#[test]
fn scaled_modes_keep_each_library_mapped_total_within_rounding() {
    for seed in 1..=15 {
        let case = case(seed);
        let order = (0..case.tables.len()).collect::<Vec<_>>();
        for mode in ["scaledTPM", "lengthScaledTPM"] {
            let imported = case.import(mode, &order, None);
            let samples = imported.sample_ids.len();
            for (s, rows) in case.tables.iter().enumerate() {
                let mapped = rows
                    .iter()
                    .filter(|(id, ..)| case.map.contains_key(id))
                    .map(|(_, _, _, count, _)| count)
                    .sum::<f64>();
                let total = (0..imported.gene_ids.len())
                    .map(|g| f64::from(imported.counts[g * samples + s]))
                    .sum::<f64>();
                let slack = imported.gene_ids.len() as f64 * 0.5 + 1e-6 * mapped;
                assert!(
                    (total - mapped).abs() <= slack,
                    "seed {seed} {mode} S{s}: {total} vs {mapped}"
                );
            }
        }
    }
}

#[test]
fn length_offsets_have_unit_geometric_mean_per_gene() {
    for seed in 1..=15 {
        let case = case(seed);
        let order = (0..case.tables.len()).collect::<Vec<_>>();
        let imported = case.import("no", &order, None);
        let factors = imported
            .normalization_factors
            .expect("no mode returns length offsets");
        let samples = imported.sample_ids.len();
        for (gene, row) in factors.chunks(samples).enumerate() {
            assert!(row.iter().all(|factor| factor.is_finite() && *factor > 0.0));
            let log_mean = row.iter().map(|factor| factor.ln()).sum::<f64>() / samples as f64;
            assert!(
                log_mean.abs() < 1e-12,
                "seed {seed} gene {gene}: {log_mean}"
            );
        }
    }
}
