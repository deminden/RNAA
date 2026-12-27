//! Fragments that belong to one gene only, by library orientation.
use super::*;
use kallistors::pseudoalign::{EcCounts, OrientationCounts};
use rnaa_storage::util::normalize_feature_id;
use std::collections::HashMap;

/// The genes of a reference and the gene of every transcript in its index.
pub(super) struct GeneGroups {
    mapping_sha256: String,
    /// In the order of the gene count matrix.
    genes: Vec<String>,
    /// By transcript; `genes.len()` for one that the annotation lacks.
    gene_of: Vec<u32>,
}

/// Totals of a run, recorded in its manifest and run statistics.
#[derive(Debug, Clone, serde::Serialize)]
pub(super) struct Summary {
    mapping_sha256: String,
    fragments_processed: u64,
    pseudoaligned_forward: u64,
    pseudoaligned_reverse: u64,
    unique_forward: u64,
    unique_reverse: u64,
}

pub(super) struct UniqueCounts<'a> {
    groups: &'a GeneGroups,
    counts: [Vec<u64>; 2],
    pub summary: Summary,
}

impl GeneGroups {
    pub fn read<'a>(
        mapping: &ManifestArtifact,
        transcripts: impl IntoIterator<Item = &'a str>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(mapping.reader_checked(fence)?);
        let mut gene_by_transcript = HashMap::new();
        let mut row = csv::StringRecord::new();
        while reader.read_record(&mut row)? {
            fence.check()?;
            let [Some(transcript), Some(gene)] = [0, 1].map(|column| row.get(column)) else {
                anyhow::bail!("transcript-to-gene table must have at least two columns");
            };
            gene_by_transcript.insert(
                normalize_feature_id(transcript).into_owned(),
                normalize_feature_id(gene).into_owned(),
            );
        }
        reader.into_inner().finish()?;
        let mut genes = gene_by_transcript.values().cloned().collect::<Vec<_>>();
        genes.sort_unstable();
        genes.dedup();
        let unknown = u32::try_from(genes.len()).context("too many genes")?;
        let gene_of = transcripts
            .into_iter()
            .map(|transcript| {
                gene_by_transcript
                    .get(normalize_feature_id(transcript).as_ref())
                    .and_then(|gene| genes.binary_search(gene).ok())
                    .map_or(unknown, |gene| gene as u32)
            })
            .collect();
        Ok(Self {
            mapping_sha256: mapping.checksum.clone(),
            genes,
            gene_of,
        })
    }

    /// The gene of a transcript, as its place in the sorted list of genes.
    pub fn gene_of(&self, transcript: u32) -> Option<usize> {
        let gene = *self.gene_of.get(transcript as usize)? as usize;
        (gene < self.genes.len()).then_some(gene)
    }

    pub fn len(&self) -> usize {
        self.genes.len()
    }

    pub fn matches(&self, mapping: &ManifestArtifact) -> bool {
        self.mapping_sha256 == mapping.checksum
    }

    pub fn count(&self, mapped: &EcCounts, orientations: &OrientationCounts) -> UniqueCounts<'_> {
        let mut counts = orientations.unique_to_groups(mapped, &self.gene_of, self.genes.len() + 1);
        for side in &mut counts {
            // Transcripts without a gene.
            side.pop();
        }
        let [pseudoaligned_forward, pseudoaligned_reverse] = orientations.aligned();
        let [unique_forward, unique_reverse] = counts.each_ref().map(|side| side.iter().sum());
        UniqueCounts {
            groups: self,
            summary: Summary {
                mapping_sha256: self.mapping_sha256.clone(),
                fragments_processed: mapped.reads_processed,
                pseudoaligned_forward,
                pseudoaligned_reverse,
                unique_forward,
                unique_reverse,
            },
            counts,
        }
    }
}

impl UniqueCounts<'_> {
    pub fn write(&self, output: impl std::io::Write, fence: &Fence<'_>) -> Result<()> {
        let [forward, reverse] = &self.counts;
        let rows = self.groups.genes.iter().zip(forward).zip(reverse);
        rnaa_formats::unique_counts::write(
            output,
            rows.map(|((gene, &forward), &reverse)| (gene.as_str(), [forward, reverse])),
            fence,
        )
    }
}
