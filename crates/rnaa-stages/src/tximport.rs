//! Native Rust equivalent of the kallisto-to-gene import performed by tximport.
//!
//! Counts are assembled in deterministic transcript and sample order. The
//! native HDF5 payload stores the exact quantifier estimates. External TSV
//! inputs share this importer without changing numerical semantics.

use std::{
    borrow::Cow,
    collections::{BTreeSet, HashMap, hash_map::Entry},
};

use anyhow::{Result, bail};
use rnaa_analysis::tximport::{AbundanceRow, GeneImport};
pub use rnaa_analysis::tximport::{ImportDiagnostics, ImportedCounts, complete_length_offsets};
use rnaa_storage::{Fence, ManifestArtifact, config::CountMode, util::normalize_feature_id};
mod grouped;
mod mapping;
pub use grouped::{QuantifiedSample, RunAbundance, import_kallisto_abundances};
pub use mapping::gene_count as mapped_gene_count;

/// Bump whenever import or offset semantics change.
pub const IMPORT_ALGORITHM_VERSION: u32 = 4;

/// Transcript positions in the first sample's file order.
type TranscriptPositions = HashMap<String, usize>;

/// The gene of each transcript, from the map that a request was made with.
pub(crate) fn transcript_genes(
    inputs: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<HashMap<String, String>> {
    mapping::read(
        crate::analysis_request::required_input(inputs, "TX2GENE")?,
        fence,
    )
}

fn gene_mapping(mapped: Vec<Option<&String>>) -> (Vec<String>, Vec<Option<usize>>) {
    let genes = mapped.iter().flatten().copied().collect::<BTreeSet<_>>();
    let positions = genes
        .iter()
        .enumerate()
        .map(|(index, gene)| (*gene, index))
        .collect::<HashMap<_, _>>();
    let gene_of = mapped
        .into_iter()
        .map(|gene| gene.map(|gene| positions[gene]))
        .collect();
    (genes.into_iter().cloned().collect(), gene_of)
}

fn import_inputs(
    samples: &[QuantifiedSample<'_>],
    mapping: &ManifestArtifact,
    mode: CountMode,
    fence: &Fence<'_>,
) -> Result<ImportedCounts> {
    let tx2gene = mapping::read(mapping, fence)?;

    // The first sample fixes the transcript order and the gene index. Later
    // samples must hold the same transcript set, in any row order. Each sample's
    // rows are accumulated in its own file order, so per-gene sums are formed
    // in exactly the order the string-keyed implementation used.
    let first = &samples[0];
    let mut index = TranscriptPositions::new();
    let mut mapped = Vec::new();
    let rows = read_sample(first, 0, fence, |transcript| {
        let position = index.len();
        match index.entry(transcript.into_owned()) {
            Entry::Vacant(slot) => {
                mapped.push(tx2gene.get(slot.key()));
                slot.insert(position);
                Ok(Some(position))
            }
            Entry::Occupied(slot) => Err(duplicate_transcript(first, slot.key())),
        }
    })?;
    let (genes, gene_of) = gene_mapping(mapped);
    drop(tx2gene);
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
            .map(|sample| read_indexed_sample(&index, sample, fence))
            .collect::<Vec<_>>();
        for (sample, rows) in chunk.iter().zip(read) {
            fence.poll()?;
            import.push_sample(&sample.sample_id, rows?)?;
        }
    }
    fence.poll()?;
    import.finish(mode)
}

/// Estimated fragments and TPM of one gene: the sums over its transcripts.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeneCount {
    pub gene_id: String,
    pub est_counts: f64,
    pub tpm: f64,
}

/// Sum one run's transcripts by gene, sorted by gene ID, without rounding or
/// scaling. The second value holds the fragments of transcripts without a gene.
pub fn gene_counts(
    abundance: &ManifestArtifact,
    mapping: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<(Vec<GeneCount>, f64)> {
    let tx2gene = mapping::read(mapping, fence)?;
    let sample = QuantifiedSample::single("run".into(), abundance.clone());
    let mut mapped = Vec::new();
    let rows = read_sample(&sample, tx2gene.len(), fence, |transcript| {
        mapped.push(tx2gene.get(transcript.as_ref()));
        Ok(Some(mapped.len() - 1))
    })?;
    let (genes, gene_of) = gene_mapping(mapped);
    let mut sums: Vec<_> = genes
        .into_iter()
        .map(|gene_id| GeneCount {
            gene_id,
            ..Default::default()
        })
        .collect();
    let mut unmapped = 0.0;
    for ((_, count, tpm, _), gene) in rows.into_iter().zip(gene_of) {
        match gene {
            Some(gene) => {
                sums[gene].est_counts += count;
                sums[gene].tpm += tpm;
            }
            None => unmapped += count,
        }
    }
    Ok((sums, unmapped))
}

fn read_indexed_sample(
    index: &TranscriptPositions,
    sample: &QuantifiedSample<'_>,
    fence: &Fence<'_>,
) -> Result<Vec<AbundanceRow>> {
    let mut seen = vec![false; index.len()];
    let mut foreign = false;
    let rows = read_sample(sample, index.len(), fence, |transcript| {
        match index.get(transcript.as_ref()) {
            Some(&position) if !seen[position] => {
                seen[position] = true;
                Ok(Some(position))
            }
            Some(_) => Err(duplicate_transcript(sample, &transcript)),
            None => {
                foreign = true;
                Ok(None)
            }
        }
    })?;
    if foreign || seen.iter().any(|seen| !seen) {
        bail!(
            "transcript set differs between abundance tables for sample '{}'; check reference identity",
            sample.sample_id
        );
    }
    Ok(rows)
}

fn duplicate_transcript(sample: &QuantifiedSample<'_>, transcript: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "empty or duplicate normalized transcript '{transcript}' in sample '{}'",
        sample.sample_id
    )
}

/// Read rows in file order and resolve each normalized transcript to its index.
fn read_sample(
    sample: &QuantifiedSample<'_>,
    expected_rows: usize,
    fence: &Fence<'_>,
    mut position: impl FnMut(Cow<'_, str>) -> Result<Option<usize>>,
) -> Result<Vec<AbundanceRow>> {
    let sample_id = &sample.sample_id;
    let mut rows = Vec::with_capacity(expected_rows);
    let visit = |row: rnaa_formats::quant_h5::QuantRow<'_>| -> Result<()> {
        let transcript = normalize_feature_id(row.target_id);
        if transcript.is_empty() {
            return Err(duplicate_transcript(sample, &transcript));
        }
        let position = position(transcript)?;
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
        crate::abundance::visit(&run.input, fence, visit)?;
    } else {
        grouped::pool(sample, fence, visit)?;
    }
    Ok(rows)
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
                let mut table = String::from("target_id\teff_length\test_counts\ttpm\tlength\n");
                for row in rows.lines() {
                    use std::fmt::Write as _;
                    writeln!(table, "{row}\t1000")?;
                }
                std::fs::write(&path, table)?;
                Ok(QuantifiedSample::single(
                    format!("S{idx}"),
                    ManifestArtifact::snapshot("ABUNDANCE", &path)?,
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        import_kallisto_abundances(
            &samples,
            &ManifestArtifact::snapshot("TX2GENE", &map)?,
            mode.parse()?,
            &Fence::never(),
        )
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
