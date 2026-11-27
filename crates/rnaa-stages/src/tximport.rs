//! Native Rust equivalent of the kallisto-to-gene import performed by tximport.
//!
//! Counts are assembled in deterministic transcript and sample order. The
//! native HDF5 payload stores the exact quantifier estimates. External TSV
//! inputs share this importer without changing numerical semantics.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use anyhow::{Result, bail};
use rnaa_analysis::tximport::{AbundanceRow, GeneImport};
pub use rnaa_analysis::tximport::{ImportDiagnostics, ImportedCounts, complete_length_offsets};
use rnaa_storage::{Fence, config::CountMode, util::normalize_feature_id};
mod grouped;
mod mapping;
pub use grouped::{QuantifiedSample, RunAbundance, import_kallisto_abundances};
pub use mapping::gene_count as mapped_gene_count;

/// Bump whenever import or offset semantics change.
pub const IMPORT_ALGORITHM_VERSION: u32 = 4;

/// Transcript positions and their genes, fixed by the first sample.
#[derive(Default)]
struct Indexed {
    ids: Vec<String>,
    positions: HashMap<String, usize>,
}

impl Indexed {
    fn gene_mapping(&self, tx2gene: &HashMap<String, String>) -> (Vec<String>, Vec<Option<usize>>) {
        let genes = self
            .ids
            .iter()
            .filter_map(|tx| tx2gene.get(tx))
            .collect::<BTreeSet<_>>();
        let positions = genes
            .iter()
            .enumerate()
            .map(|(index, gene)| (*gene, index))
            .collect::<HashMap<_, _>>();
        let gene_of = self
            .ids
            .iter()
            .map(|tx| tx2gene.get(tx).map(|gene| positions[gene]))
            .collect();
        (genes.into_iter().cloned().collect(), gene_of)
    }
}

fn import_inputs(
    samples: &[QuantifiedSample],
    tx2gene_path: &Path,
    mode: CountMode,
    expected: Option<&[rnaa_storage::ManifestArtifact]>,
    fence: &Fence<'_>,
) -> Result<ImportedCounts> {
    let tx2gene = mapping::read(tx2gene_path, expected, fence)?;

    // The first sample fixes the transcript order and the gene index. Later
    // samples must hold the same transcript set, in any row order. Each sample's
    // rows are accumulated in its own file order, so per-gene sums are formed
    // in exactly the order the string-keyed implementation used.
    let first = &samples[0];
    let (rows, built) = read_sample(None, first, expected, fence)?;
    let index = built.expect("the first sample builds the index");
    let (genes, gene_of) = index.gene_mapping(&tx2gene);
    let mut import = GeneImport::new(genes, gene_of, samples.len())?;
    import.push_sample(&first.sample_id, rows)?;
    // Later samples are read and decoded in parallel, one batch per thread of
    // the current pool, then summed one after another in sample order: the
    // unmapped-length fallback accumulates across samples, so its order is
    // part of the result.
    let batch = rayon::current_num_threads().max(1);
    for chunk in samples[1..].chunks(batch) {
        use rayon::prelude::*;
        let read = chunk
            .par_iter()
            .map(|sample| read_sample(Some(&index), sample, expected, fence))
            .collect::<Vec<_>>();
        for (sample, rows) in chunk.iter().zip(read) {
            fence.poll()?;
            let (rows, _) = rows?;
            import.push_sample(&sample.sample_id, rows)?;
        }
    }
    fence.poll()?;
    import.finish(mode)
}

/// Reads one sample's rows in file order. The first sample defines the
/// transcript index; later ones must hold exactly the same transcript set.
///
/// With no `known` index this is the first sample: it builds and returns the
/// index. Later samples only read `known`, so they can be read in parallel.
fn read_sample(
    known: Option<&Indexed>,
    sample: &QuantifiedSample,
    expected: Option<&[rnaa_storage::ManifestArtifact]>,
    fence: &Fence<'_>,
) -> Result<(Vec<AbundanceRow>, Option<Indexed>)> {
    let sample_id = &sample.sample_id;
    let first = known.is_none();
    let mut built = Indexed::default();
    let expected_rows = known.map_or(0, |index| index.ids.len());
    let mut rows = Vec::with_capacity(expected_rows);
    let mut seen = vec![false; expected_rows];
    let mut foreign = false;
    let visit = |row: rnaa_formats::quant_h5::QuantRow<f64, &str>| -> Result<()> {
        let tx = normalize_feature_id(row.target_id);
        let duplicate = || {
            anyhow::anyhow!(
                "empty or duplicate normalized transcript '{tx}' in sample '{sample_id}'"
            )
        };
        if tx.is_empty() {
            return Err(duplicate());
        }
        let position = if let Some(index) = known {
            match index.positions.get(tx.as_ref()) {
                Some(&position) if !seen[position] => {
                    seen[position] = true;
                    Some(position)
                }
                Some(_) => return Err(duplicate()),
                None => {
                    foreign = true;
                    None
                }
            }
        } else {
            if built
                .positions
                .insert(tx.as_ref().to_owned(), built.ids.len())
                .is_some()
            {
                return Err(duplicate());
            }
            built.ids.push(tx.into_owned());
            Some(built.ids.len() - 1)
        };
        if !row.has_valid_abundance() {
            bail!(
                "invalid abundance values for transcript '{}' in sample '{sample_id}'",
                row.target_id
            );
        }
        rows.push((position, row.est_counts, row.tpm, row.eff_length));
        Ok(())
    };
    if let [run] = sample.runs.as_slice() {
        crate::abundance::visit(&run.path, expected, fence, visit)?;
    } else {
        grouped::pool(sample, expected, fence, visit)?;
    }
    if !first && (foreign || seen.iter().any(|seen| !seen)) {
        bail!(
            "transcript set differs between abundance tables for sample '{sample_id}'; check reference identity"
        );
    }
    Ok((rows, first.then_some(built)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    fn import(rows: &[&str], mapping: &str, mode: &str) -> Result<ImportedCounts> {
        let temp = TempDir::new()?;
        let map = temp.path().join("tx2gene.tsv");
        std::fs::write(&map, format!("transcript_id\tgene_id\n{mapping}"))?;
        let samples = rows
            .iter()
            .enumerate()
            .map(|(idx, rows)| {
                let path = temp.path().join(format!("{idx}.tsv"));
                std::fs::write(
                    &path,
                    format!("target_id\teff_length\test_counts\ttpm\n{rows}"),
                )?;
                Ok(QuantifiedSample::single(format!("S{idx}"), path))
            })
            .collect::<Result<Vec<_>>>()?;
        import_kallisto_abundances(&samples, &map, mode.parse()?, None, &Fence::never())
    }

    #[test]
    fn length_scaled_tpm_uses_across_sample_average_lengths() {
        let a = "t1\t100\t100\t500000\nt2\t100\t100\t500000\n";
        let b = "t2\t100\t50\t500000\nt1\t300\t150\t500000\n";
        let data = import(&[a, b], "t1\tG1\nt2\tG2\n", "lengthScaledTPM").unwrap();
        // Arithmetic oracle: mean lengths [200,100], TPM weights 2:1,
        // each library has 200 counts. R round(c(400/3,200/3)) = [133,67].
        assert_eq!(data.counts, [133, 133, 67, 67]);
        assert!(data.normalization_factors.is_none());
        let reverse = import(&[b, a], "t1\tG1\nt2\tG2\n", "lengthScaledTPM").unwrap();
        assert_eq!(data.counts, reverse.counts);
    }

    #[test]
    fn zero_abundance_lengths_are_imputed_from_expressed_samples() {
        let a = "t1\t100\t0\t0\nt2\t500\t0\t0\nt3\t100\t100\t1000000\n";
        let b = "t1\t100\t0\t0\nt2\t500\t100\t500000\nt3\t100\t100\t500000\n";
        let data = import(&[a, b], "t1\tG1\nt2\tG1\nt3\tG2\n", "no").unwrap();
        for value in data.normalization_factors.unwrap() {
            assert!((value - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn all_zero_gene_uses_unweighted_transcript_sample_average() {
        let a = "t1\t100\t0\t0\nt2\t500\t0\t0\nt3\t100\t100\t1000000\n";
        let b = "t1\t300\t0\t0\nt2\t700\t0\t0\nt3\t100\t100\t1000000\n";
        let data = import(&[a, b], "t1\tG1\nt2\tG1\nt3\tG2\n", "no").unwrap();
        assert_eq!(data.counts, [0, 0, 100, 100]);
        for value in data.normalization_factors.unwrap() {
            assert!((value - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn gencode_headers_and_par_y_identifiers_map_consistently() {
        let a = "ENST1.2|ENSG1.3|label|\t100\t2.5\t500000\nENST1.2_PAR_Y|ENSG1.3_PAR_Y|label|\t100\t3.5\t500000\n";
        let data = import(&[a, a], "ENST1\tENSG1\nENST1_PAR_Y\tENSG1_PAR_Y\n", "no").unwrap();
        assert_eq!(data.gene_ids, ["ENSG1", "ENSG1_PAR_Y"]);
        assert_eq!(data.counts, [2, 2, 4, 4]);
        assert_eq!(data.diagnostics[0].mapped_transcripts, 2);
    }

    #[test]
    fn rejects_ambiguous_or_inconsistent_inputs() {
        let a = "t1\t100\t100\t1000000\n";
        for (rows, map, mode) in [
            (vec![a, a], "t1\tG1\nt1\tG2\n", "no"),
            (vec![a, "t2\t100\t100\t1000000\n"], "t1\tG1\nt2\tG2\n", "no"),
            (vec![a, a], "t1\tG1\n", "dtuScaledTPM"),
            (
                vec!["t1.1\t100\t1\t1\nt1.2\t100\t1\t1\n"; 2],
                "t1\tG1\n",
                "no",
            ),
        ] {
            assert!(import(&rows, map, mode).is_err());
        }
    }
}
