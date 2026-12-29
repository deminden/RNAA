//! Cooperative admission for fresh normalization/DE, independent of cache keys.
use anyhow::{Context, Result, bail};
use rnaa_stages::abundance;
use rnaa_storage::{ManifestArtifact, resources::ResourceRequest};
use std::path::Path;

pub(super) const PROCESS_MEMORY_BYTES: u64 = 64 * 1024 * 1024;

#[derive(Debug, serde::Serialize)]
pub(super) struct Estimate {
    pub memory_bytes: u64,
    pub lrt_memory_bytes: u64,
    pub genes_upper: u64,
    pub output_bytes: u64,
    pub pooling_memory_bytes: u64,
    pub model: &'static str,
}

/// Planned DE input sizes.
struct Shape {
    /// Largest single input (abundance bounds include identifier expansion).
    largest: u128,
    /// Mapping, annotation and other text inputs.
    text: u128,
    /// Distinct normalized gene identifiers in the authenticated map.
    genes: u128,
    mapping_bytes: u128,
    transcripts: u128,
    /// Whether matrices of unique fragments are written.
    unique: bool,
    /// Whether transcripts are tested too.
    isoforms: bool,
}

impl Estimate {
    /// Inspection opens one bounded reader or counts mapped genes at a time.
    pub fn inspection_bytes(inputs: &[ManifestArtifact]) -> Result<u64> {
        let mapping = inputs
            .iter()
            .filter(|input| input.kind == "TX2GENE")
            .map(|input| input.bytes)
            .max()
            .unwrap_or_default()
            .checked_mul(32)
            .context("DE mapping inspection memory overflow")?;
        Ok(mapping.max(rnaa_formats::quant_h5::QuantReader::EXPORT_MEMORY_BYTES))
    }

    /// Fitting decodes and retains transcript rows in addition to reader scratch.
    pub fn decoder_bytes(inputs: &[ManifestArtifact]) -> Result<u64> {
        inputs
            .iter()
            .filter(|input| input.kind == "TX2GENE" || input.kind.starts_with("ABUNDANCE:"))
            .map(|input| input.bytes)
            .max()
            .unwrap_or_default()
            .checked_mul(32)
            .context("DE decoder memory overflow")
    }

    pub fn capture(
        inputs: &[ManifestArtifact],
        samples: usize,
        contrasts: usize,
        pooling_samples: usize,
        threads: usize,
        fence: &rnaa_storage::Fence<'_>,
    ) -> Result<Self> {
        let mut largest = 0_u128;
        let mut text = 0_u128;
        let mut genes = None;
        let mut mapping_bytes = 0;
        let mut transcripts = 0_u128;
        let mut abundance_bytes = 0_u128;
        let mut unique = false;
        let mut isoforms = false;
        for input in inputs {
            fence.poll()?;
            if input.kind.starts_with("ABUNDANCE:") {
                let (rows, identifiers) = abundance::bounds(input, fence)?;
                transcripts = transcripts.max(u128::from(rows));
                // Long HDF5 identifiers can expand beyond compressed input size.
                let bound = u128::from(input.bytes.max(identifiers));
                abundance_bytes = abundance_bytes
                    .checked_add(bound)
                    .context("DE abundance input total overflow")?;
                largest = largest.max(bound);
                continue;
            }
            // Read one row at a time into a sum per gene; the per-cell
            // allowance covers those and both matrices.
            if input.kind.starts_with(abundance::UNIQUE_ROLE) {
                unique = true;
                continue;
            }
            // The isoform stage asks for its memory after the gene-level fit.
            if [abundance::BOOTSTRAP_ROLE, abundance::CLASSES_ROLE]
                .iter()
                .any(|role| input.kind.starts_with(role))
            {
                isoforms = true;
                continue;
            }
            let size = u128::from(input.bytes);
            largest = largest.max(size);
            text = text.checked_add(size).context("DE input total overflow")?;
            if input.kind == "TX2GENE" {
                genes = Some(u128::from(rnaa_stages::tximport::mapped_gene_count(
                    input, fence,
                )?));
                mapping_bytes = size;
            } else {
                input.text_row_bound(fence)?;
            }
        }
        Self::for_shape(
            Shape {
                largest,
                text,
                genes: genes.context("DE resource plan is missing TX2GENE")?,
                mapping_bytes,
                transcripts,
                unique,
                isoforms,
            },
            samples,
            contrasts,
            abundance_bytes,
            pooling_samples,
            threads,
        )
    }

    fn for_shape(
        shape: Shape,
        samples: usize,
        contrasts: usize,
        abundance_bytes: u128,
        pooling_samples: usize,
        threads: usize,
    ) -> Result<Self> {
        let Shape {
            largest,
            text,
            genes,
            mapping_bytes,
            transcripts,
            unique,
            isoforms,
        } = shape;
        let samples = samples as u128;
        let contrasts = contrasts as u128;
        if samples < 2 {
            bail!("DE resource planning requires at least two biological samples");
        }
        if pooling_samples as u128 > samples {
            bail!("invalid DE pooling sample count");
        }
        let calculate = || -> Option<(u128, u128, u128, u128)> {
            // Abundance may omit transcripts but cannot add a gene to the
            // authenticated map. Charge the full map's parsing and hash table
            // separately since those allocations precede digest confirmation.
            let cells = genes.checked_mul(samples)?;
            // Import consumes a batch before decoding the next one. The first
            // sample's growing row vector may need twice the final capacity.
            // Allow 64 bytes per live row for the tuple and duplicate check.
            let decoded_samples = (threads as u128).min(samples - 1).max(2);
            let decoded_rows = transcripts.checked_mul(decoded_samples)?.checked_mul(64)?;
            // Replacement can retain both fits, replacement counts and the
            // Cook's refit plan. Below seven samples no cell can qualify.
            let replacement = if samples >= 7 {
                cells.checked_mul(96)?
            } else {
                0
            };
            // PCA and sample profiles use the same bounded gene panel.
            let qc = if samples >= 3 {
                genes
                    .min(rnaa_analysis::cohort_qc::QC_GENES as u128)
                    .checked_mul(samples)?
                    .checked_mul(64)?
            } else {
                0
            };
            // Each active sample keeps one accumulated transcript map and
            // one run's decoder and duplicate check. No pooled rows survive
            // their import batch.
            let pooling = if pooling_samples == 0 {
                0
            } else {
                let active = (pooling_samples.min(threads.max(1)) as u128).min(samples - 1);
                let input_bytes = abundance_bytes.min(largest.checked_mul(active * 2)?);
                input_bytes
                    .checked_mul(4)?
                    .checked_add(transcripts.checked_mul(active)?.checked_mul(256)?)?
            };
            let memory = u128::from(PROCESS_MEMORY_BYTES)
                .checked_add(largest.checked_mul(8)?)?
                .checked_add(transcripts.checked_mul(128)?)?
                .checked_add(decoded_rows)?
                .checked_add(mapping_bytes.checked_mul(64)?)?
                .checked_add(cells.checked_mul(64)?)?
                .checked_add(replacement)?
                .checked_add(qc)?
                .checked_add(pooling)?
                .checked_add(genes.checked_mul(1024)?)?
                .checked_add(samples.checked_add(1)?.checked_pow(2)?.checked_mul(256)?)?;
            // Outputs are native HDF5 (see `MatrixPlan`): counts as u32,
            // normalised and transformed values as f64, one table per contrast,
            // each with chunk metadata and three copies of its labels.
            let labels = text
                .checked_mul(2)?
                .checked_add(genes.checked_mul(32)?)?
                .checked_add(samples.checked_mul(80)?)?;
            let hdf5 = |values: u128| -> Option<u128> {
                values
                    .checked_add(values.checked_div(8192)?.checked_add(1)?.checked_mul(256)?)?
                    .checked_add(2 * 1024 * 1024)?
                    .checked_add(labels.checked_mul(3)?)
            };
            let output = (16 * 1024 * 1024_u128)
                .checked_add(hdf5(cells.checked_mul(4)?)?.checked_mul(if unique {
                    3
                } else {
                    1
                })?)?
                .checked_add(hdf5(cells.checked_mul(8)?)?.checked_mul(2)?)?
                .checked_add(hdf5(genes.checked_mul(7 * 8)?)?.checked_mul(contrasts)?)?
                .checked_add(samples.checked_add(1)?.checked_pow(2)?.checked_mul(384)?)?
                .checked_add(labels.checked_mul(4)?)?;
            let output = if isoforms {
                let names = transcripts.checked_mul(160)?;
                output
                    .checked_add(hdf5(transcripts.checked_mul(samples)?.checked_mul(8)?)?)?
                    .checked_add(
                        hdf5(transcripts.checked_mul(11 * 9)?)?
                            .checked_add(names)?
                            .checked_mul(contrasts)?,
                    )?
                    .checked_add(names)?
            } else {
                output
            };
            let reduced_fits = if samples >= 7 { 2 } else { 1 };
            Some((
                memory,
                output,
                pooling,
                cells.checked_mul(64 * reduced_fits)?,
            ))
        };
        let (memory, output, pooling, lrt) =
            calculate().context("DE resource estimate overflow")?;
        Ok(Self {
            memory_bytes: memory
                .try_into()
                .context("DE memory estimate exceeds byte accounting")?,
            lrt_memory_bytes: lrt
                .try_into()
                .context("LRT memory estimate exceeds byte accounting")?,
            genes_upper: genes
                .try_into()
                .context("DE gene bound exceeds byte accounting")?,
            output_bytes: output
                .try_into()
                .context("DE output estimate exceeds byte accounting")?,
            pooling_memory_bytes: pooling
                .try_into()
                .context("DE pooling estimate exceeds byte accounting")?,
            model: "native-de-import-fit-publication-v10",
        })
    }

    pub fn request(&self, output: &Path) -> ResourceRequest {
        ResourceRequest::on_disk(1, self.memory_bytes, output.into(), self.output_bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn shape(bytes: u128, genes: u128, transcripts: u128) -> Shape {
        Shape {
            largest: bytes,
            text: bytes,
            genes,
            mapping_bytes: bytes,
            transcripts,
            unique: false,
            isoforms: false,
        }
    }
    #[test]
    fn sample_matrix_and_contrast_growth_are_accounted_and_overflow_is_rejected() -> Result<()> {
        let base = Estimate::for_shape(shape(1024, 100, 1000), 4, 1, 512, 0, 1)?;
        let wider = Estimate::for_shape(shape(1024, 100, 1000), 8, 1, 512, 0, 1)?;
        assert!(wider.memory_bytes > base.memory_bytes);
        assert!(wider.output_bytes > base.output_bytes);
        assert!(
            Estimate::for_shape(shape(1024, 100, 1000), 4, 2, 512, 0, 1)?.output_bytes
                > base.output_bytes
        );
        assert!(Estimate::for_shape(shape(u128::MAX, 100, 1000), 4, 1, 512, 0, 1).is_err());
        assert!(Estimate::for_shape(shape(1024, 100, 1000), 1, 1, 512, 0, 1).is_err());
        let estimate =
            |threads| Estimate::for_shape(shape(1024, 100, 1000), 48, 1, 512, 0, threads);
        assert!(estimate(4)?.memory_bytes < estimate(8)?.memory_bytes);
        assert_eq!(estimate(47)?.memory_bytes, estimate(64)?.memory_bytes);
        Ok(())
    }
    #[test]
    fn planning_checks_cancellation_and_changed_sizes() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("mapping.tsv");
        std::fs::write(&path, "tx\tgene\na\tb")?;
        let input = ManifestArtifact::snapshot("TX2GENE", &path)?;
        Estimate::capture(
            std::slice::from_ref(&input),
            2,
            0,
            0,
            1,
            &rnaa_storage::Fence::never(),
        )?;
        assert!(
            Estimate::capture(
                std::slice::from_ref(&input),
                2,
                0,
                0,
                1,
                &rnaa_storage::Fence::new(&|| bail!("cancelled"))
            )
            .is_err()
        );
        std::fs::write(&path, "tx\tgene\na\tb\nc\td\n")?;
        assert!(Estimate::capture(&[input], 2, 0, 0, 1, &rnaa_storage::Fence::never()).is_err());
        Ok(())
    }

    #[test]
    fn row_planning_accepts_cr_records_and_unterminated_final_records() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("mapping.tsv");
        let capture = |content: &str| -> Result<Estimate> {
            std::fs::write(&path, content)?;
            Estimate::capture(
                &[ManifestArtifact::snapshot("TX2GENE", &path)?],
                2,
                0,
                0,
                1,
                &rnaa_storage::Fence::never(),
            )
        };
        let lf = capture("tx\tgene\na\tb\nc\td")?;
        let cr = capture("tx\tgene\ra\tb\rc\td")?;
        assert_eq!(lf.memory_bytes, cr.memory_bytes);
        assert_eq!(lf.output_bytes, cr.output_bytes);
        assert!(capture("tx\tgene\r\na\tb\r\nc\td")?.memory_bytes >= lf.memory_bytes);
        Ok(())
    }

    #[test]
    fn planning_counts_normalized_genes_across_transcript_rows() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("mapping.tsv");
        let original = "tx\tgene\na\tENSG1.1\nb\tENSG1.2\nc\tENSG2.1\n";
        std::fs::write(&path, original)?;
        let input = [ManifestArtifact::snapshot("TX2GENE", &path)?];
        let estimate = Estimate::capture(&input, 96, 1, 0, 4, &rnaa_storage::Fence::never())?;
        assert_eq!(estimate.genes_upper, 2);
        std::fs::write(path, original.replace("ENSG1.2", "ENSG3.2"))?;
        assert!(Estimate::capture(&input, 96, 1, 0, 4, &rnaa_storage::Fence::never()).is_err());
        Ok(())
    }

    #[test]
    fn pooled_samples_need_memory_and_both_paths_reserve_only_output_disk() -> Result<()> {
        let base = Estimate::for_shape(shape(1024, 100, 1000), 4, 1, 512, 0, 1)?;
        assert_eq!(base.pooling_memory_bytes, 0);
        let pooled = Estimate::for_shape(shape(1024, 100, 1000), 4, 1, 512, 1, 1)?;
        assert!(pooled.pooling_memory_bytes > 0);
        let all_pooled =
            |threads| Estimate::for_shape(shape(1024, 100, 1000), 4, 1, 512, 4, threads);
        assert_eq!(
            all_pooled(1)?.pooling_memory_bytes,
            pooled.pooling_memory_bytes
        );
        assert!(all_pooled(2)?.pooling_memory_bytes > pooled.pooling_memory_bytes);
        assert_eq!(
            pooled.memory_bytes,
            base.memory_bytes + pooled.pooling_memory_bytes
        );
        let output = Path::new("project/de");
        let disks = base.request(output).disks;
        assert_eq!(disks.len(), 1);
        assert_eq!(disks[0].path, output);
        assert_eq!(disks[0].bytes, base.output_bytes);
        assert_eq!(pooled.request(output).disks, disks);
        Ok(())
    }

    #[test]
    fn hdf5_planning_uses_declared_transcript_shape_without_copy_disk() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("abundance.h5");
        let names = (0..1003).map(|i| format!("tx{i}")).collect::<Vec<_>>();
        let ids = names.iter().map(String::as_str).collect::<Vec<_>>();
        rnaa_formats::quant_h5::write(
            std::fs::File::create(&path)?,
            rnaa_formats::quant_h5::QuantValues {
                ids: &ids,
                lengths: &vec![100; ids.len()],
                effective_lengths: &vec![50.0; ids.len()],
                counts: &vec![1.0; ids.len()],
                tpm: &vec![0.25; ids.len()],
            },
            &rnaa_storage::Fence::never(),
        )?;
        let hdf = ManifestArtifact::snapshot("ABUNDANCE:RUN", &path)?;
        let mapping = root.path().join("mapping.tsv");
        std::fs::write(&mapping, "transcript\tgene\ntx0\tG\n")?;
        let map = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
        let expected = Estimate::for_shape(
            Shape {
                largest: u128::from(hdf.bytes.max(map.bytes)),
                text: u128::from(map.bytes),
                genes: 1,
                mapping_bytes: u128::from(map.bytes),
                transcripts: 1003,
                unique: false,
                isoforms: false,
            },
            2,
            0,
            hdf.bytes as u128,
            0,
            1,
        )?;
        let inputs = [hdf.clone(), map];
        let actual = Estimate::capture(&inputs, 2, 0, 0, 1, &rnaa_storage::Fence::never())?;
        assert_eq!(actual.memory_bytes, expected.memory_bytes);
        assert_eq!(actual.output_bytes, expected.output_bytes);
        assert_eq!(
            Estimate::inspection_bytes(&inputs)?,
            rnaa_formats::quant_h5::QuantReader::EXPORT_MEMORY_BYTES,
        );
        assert_eq!(Estimate::decoder_bytes(&inputs)?, hdf.bytes * 32);
        std::fs::write(&path, b"changed")?;
        assert!(Estimate::capture(&inputs, 2, 0, 0, 1, &rnaa_storage::Fence::never()).is_err());
        Ok(())
    }
}
