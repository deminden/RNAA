//! Cooperative admission for fresh normalization/DE, independent of cache keys.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact,
    resources::{DiskRequest, ResourceRequest},
};
use rnaa_stages::abundance_source::{AbundanceInputPlan, AbundanceSources};
use std::{io::Read, path::Path};

#[derive(Debug, serde::Serialize)]
pub(super) struct Estimate {
    pub memory_bytes: u64,
    pub output_bytes: u64,
    pub pooling_bytes: u64,
    pub frozen_input_bytes: u64,
    pub model: &'static str,
}

impl Estimate {
    /// Metadata inspection happens before the fit claim. Its parser has a fixed
    /// read/cache budget, and one authenticated private abundance copy at a time.
    pub fn inspection_request(inputs: &[ManifestArtifact]) -> Result<ResourceRequest> {
        let bytes = inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
            .map(|input| input.bytes)
            .max()
            .unwrap_or(0);
        Ok(ResourceRequest {
            memory_bytes: bytes
                .checked_mul(32)
                .and_then(|n| n.checked_add(64 * 1024 * 1024))
                .context("DE inspection memory overflow")?,
            disks: if bytes == 0 {
                Vec::new()
            } else {
                vec![DiskRequest {
                    path: std::env::temp_dir(),
                    bytes,
                }]
            },
            ..Default::default()
        })
    }

    #[cfg(test)]
    pub fn capture(
        inputs: &[ManifestArtifact],
        samples: usize,
        contrasts: usize,
        pooling_samples: usize,
        check: impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Ok(Self::capture_with_sources(
            inputs,
            samples,
            contrasts,
            pooling_samples,
            &rnaa_stages::abundance_source::OriginalAbundanceSources,
            &check,
        )?
        .0)
    }

    pub fn capture_with_sources(
        inputs: &[ManifestArtifact],
        samples: usize,
        contrasts: usize,
        pooling_samples: usize,
        sources: &impl AbundanceSources,
        check: &impl Fn() -> Result<()>,
    ) -> Result<(Self, Vec<AbundanceInputPlan>)> {
        let mut plans = Vec::new();
        let mut bytes = 0_u128;
        let mut genes = None;
        let mut transcripts = 0_u128;
        let mut abundance_bytes = 0_u128;
        for input in inputs {
            check()?;
            if input.kind.starts_with("ABUNDANCE:") {
                let plan = AbundanceInputPlan::capture_checked(sources.source(input)?, check)?;
                transcripts = transcripts.max(u128::from(plan.transcripts_bound()));
                // Long HDF5 identifiers can expand beyond compressed input size.
                let bound = input.bytes.max(plan.identifier_bytes_bound());
                abundance_bytes += u128::from(bound);
                bytes = bytes
                    .checked_add(u128::from(bound))
                    .context("DE input total overflow")?;
                plans.push(plan);
                continue;
            }
            // Fixed-size reads count a conservative row upper bound, including
            // quoted newlines and a final record without a newline. No CSV rows
            // or identifiers are retained during planning.
            let mut file = input.reader_checked(&check)?;
            let mut buffer = [0_u8; 64 * 1024];
            let mut size = 0_u64;
            let mut lines = 1_u128;
            loop {
                check()?;
                let count = file.read(&mut buffer)?;
                if count == 0 {
                    break;
                }
                size = size
                    .checked_add(count as u64)
                    .context("DE input size overflow")?;
                if size > input.bytes {
                    bail!("DE input grew during resource planning");
                }
                lines += buffer[..count]
                    .iter()
                    .filter(|&&byte| matches!(byte, b'\n' | b'\r'))
                    .count() as u128;
            }
            if size != input.bytes {
                bail!("DE input size changed during resource planning");
            }
            file.finish()?;
            bytes = bytes
                .checked_add(size as u128)
                .context("DE input total overflow")?;
            if input.kind == "TX2GENE" {
                genes = Some(lines);
            }
        }
        let estimate = Self::for_shape(
            bytes,
            genes.context("DE resource plan is missing TX2GENE")?,
            transcripts,
            samples,
            contrasts,
            abundance_bytes,
            pooling_samples,
        )?;
        Ok((estimate, plans))
    }

    fn for_shape(
        bytes: u128,
        genes: u128,
        transcripts: u128,
        samples: usize,
        contrasts: usize,
        abundance_bytes: u128,
        pooling_samples: usize,
    ) -> Result<Self> {
        let samples = samples as u128;
        let contrasts = contrasts as u128;
        if samples < 2 {
            bail!("DE resource planning requires at least two biological samples");
        }
        if pooling_samples as u128 > samples {
            bail!("invalid DE pooling sample count");
        }
        let calculate = || -> Option<(u128, u128, u128)> {
            let cells = genes.checked_mul(samples)?;
            // Import stores transcript maps and sample matrices. Fitting retains
            // count/offset/mean/weight/coefficient matrices and their transforms.
            // The sample-design solver (including rlog) has quadratic workspace.
            // These are conservative estimates, not native allocator hard caps.
            let memory = (128 * 1024 * 1024_u128)
                .checked_add(bytes.checked_mul(8)?)?
                .checked_add(transcripts.checked_mul(samples)?.checked_mul(128)?)?
                .checked_add(cells.checked_mul(384)?)?
                .checked_add(genes.checked_mul(1024)?)?
                .checked_add(samples.checked_add(1)?.checked_pow(2)?.checked_mul(256)?)?;
            let copies = 6_u128.checked_add(contrasts.checked_mul(2)?)?;
            // Decimal Display can expand tiny/large finite f64 values to over
            // 300 characters; scientific input notation is not an output bound.
            let output = (8 * 1024 * 1024_u128)
                .checked_add(bytes.checked_mul(copies)?.checked_mul(2)?)?
                .checked_add(cells.checked_mul(384)?.checked_mul(6)?)?
                .checked_add(samples.checked_add(1)?.checked_pow(2)?.checked_mul(384)?)?
                .checked_add(genes.checked_mul(contrasts)?.checked_mul(7 * 384 * 2)?)?;
            let pooling = if pooling_samples == 0 {
                0
            } else {
                abundance_bytes.checked_mul(4)?.checked_add(
                    transcripts
                        .checked_mul(pooling_samples as u128)?
                        .checked_mul(2048)?,
                )?
            };
            Some((memory, output, pooling))
        };
        let (memory, output, pooling) = calculate().context("DE resource estimate overflow")?;
        u64::try_from(
            pooling
                .checked_add(abundance_bytes)
                .context("DE scratch estimate overflow")?,
        )
        .context("DE scratch estimate exceeds byte accounting")?;
        Ok(Self {
            memory_bytes: memory
                .try_into()
                .context("DE memory estimate exceeds byte accounting")?,
            output_bytes: output
                .try_into()
                .context("DE output estimate exceeds byte accounting")?,
            pooling_bytes: pooling
                .try_into()
                .context("DE pooling estimate exceeds byte accounting")?,
            frozen_input_bytes: abundance_bytes
                .try_into()
                .context("DE frozen import size exceeds byte accounting")?,
            model: "native-de-import-fit-publication-v3",
        })
    }

    pub fn request(&self, output: &Path) -> ResourceRequest {
        let mut disks = vec![DiskRequest {
            path: output.into(),
            bytes: self.output_bytes,
        }];
        if self.pooling_bytes > 0 || self.frozen_input_bytes > 0 {
            disks.push(DiskRequest {
                path: std::env::temp_dir(),
                // Both fields were bounded using u128 during planning. Reject
                // overflow in capture rather than returning an invalid claim.
                bytes: self.pooling_bytes + self.frozen_input_bytes,
            });
        }
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: self.memory_bytes,
            disks,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sample_matrix_and_contrast_growth_are_accounted_and_overflow_is_rejected() -> Result<()> {
        let base = Estimate::for_shape(1024, 100, 1000, 4, 1, 512, 0)?;
        let wider = Estimate::for_shape(1024, 100, 1000, 8, 1, 512, 0)?;
        assert!(wider.memory_bytes > base.memory_bytes);
        assert!(wider.output_bytes > base.output_bytes);
        assert!(
            Estimate::for_shape(1024, 100, 1000, 4, 2, 512, 0)?.output_bytes > base.output_bytes
        );
        assert!(Estimate::for_shape(u128::MAX, 100, 1000, 4, 1, 512, 0).is_err());
        assert!(Estimate::for_shape(1024, 100, 1000, 1, 1, 512, 0).is_err());
        Ok(())
    }
    #[test]
    fn planning_checks_cancellation_and_changed_sizes() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("mapping.tsv");
        std::fs::write(&path, "tx\tgene\na\tb")?;
        let input = ManifestArtifact::snapshot("TX2GENE", &path)?;
        Estimate::capture(std::slice::from_ref(&input), 2, 0, 0, || Ok(()))?;
        assert!(
            Estimate::capture(std::slice::from_ref(&input), 2, 0, 0, || bail!("cancelled"))
                .is_err()
        );
        std::fs::write(&path, "tx\tgene\na\tb\nc\td\n")?;
        assert!(Estimate::capture(&[input], 2, 0, 0, || Ok(())).is_err());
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
                || Ok(()),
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
    fn scratch_covers_frozen_inputs_and_additional_pooled_samples() -> Result<()> {
        let base = Estimate::for_shape(1024, 100, 1000, 4, 1, 512, 0)?;
        assert_eq!(base.pooling_bytes, 0);
        let pooled = Estimate::for_shape(1024, 100, 1000, 4, 1, 512, 1)?;
        assert!(pooled.pooling_bytes > 0);
        assert_eq!(base.frozen_input_bytes, 512);
        assert_eq!(base.request(Path::new(".")).disks.len(), 2);
        assert_eq!(pooled.request(Path::new(".")).disks.len(), 2);
        Ok(())
    }

    #[test]
    fn hdf5_planning_uses_declared_transcript_shape_and_reserves_frozen_bytes() -> Result<()> {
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
            &|| Ok(()),
        )?;
        let hdf = ManifestArtifact::snapshot("ABUNDANCE:RUN", &path)?;
        let mapping = root.path().join("mapping.tsv");
        std::fs::write(&mapping, "transcript\tgene\ntx0\tG\n")?;
        let map = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
        let expected = Estimate::for_shape(
            u128::from(hdf.bytes + map.bytes),
            3,
            1003,
            2,
            0,
            hdf.bytes as u128,
            0,
        )?;
        let inputs = [hdf.clone(), map];
        let actual = Estimate::capture(&inputs, 2, 0, 0, || Ok(()))?;
        assert_eq!(actual.memory_bytes, expected.memory_bytes);
        assert_eq!(actual.output_bytes, expected.output_bytes);
        assert_eq!(actual.frozen_input_bytes, hdf.bytes);
        assert_eq!(
            Estimate::inspection_request(&inputs)?.disks[0].bytes,
            hdf.bytes
        );
        std::fs::write(&path, b"changed")?;
        assert!(Estimate::capture(&inputs, 2, 0, 0, || Ok(())).is_err());
        Ok(())
    }
}
