//! Scalar bounds and authority fingerprints; no decoder or read pin survives.
use super::AbundanceSource;
use anyhow::{Context, Result};
use rnaa_core::{
    ManifestArtifact, generations::representations::RepresentationReadPlan,
    resources::ResourceRequest,
};
use std::io::Read;

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct AbundanceInputPlan {
    logical: ManifestArtifact,
    representation: Option<RepresentationReadPlan>,
    transcripts_bound: u64,
    identifier_bytes_bound: u64,
    exact_shape: bool,
}
impl AbundanceInputPlan {
    pub fn capture_checked(
        source: AbundanceSource<'_>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        source.validate_work(source.inspection_request()?)?;
        let (transcripts_bound, identifier_bytes_bound, exact_shape) = if source.is_hdf5() {
            let shape = source.inspect_hdf5(check)?;
            (shape.transcripts, shape.identifier_bytes, true)
        } else {
            let input = source.identity();
            let mut reader = input.reader_checked(check)?;
            let mut buffer = [0_u8; 64 * 1024];
            // CR, LF, quoted line breaks and an unterminated final record all
            // count toward this conservative bound. No CSV strings are decoded.
            let mut lines = 1_u64;
            loop {
                check()?;
                let n = reader.read(&mut buffer)?;
                if n == 0 {
                    break;
                }
                lines = lines
                    .checked_add(
                        buffer[..n]
                            .iter()
                            .filter(|&&byte| matches!(byte, b'\r' | b'\n'))
                            .count() as u64,
                    )
                    .context("abundance row bound overflow")?;
            }
            reader.finish()?;
            (lines, input.bytes, false)
        };
        source.verify(check)?;
        Ok(Self {
            logical: source.identity().clone(),
            representation: source.representation().cloned(),
            transcripts_bound,
            identifier_bytes_bound,
            exact_shape,
        })
    }
    pub fn logical(&self) -> &ManifestArtifact {
        &self.logical
    }
    pub fn transcripts_bound(&self) -> u64 {
        self.transcripts_bound
    }
    pub fn identifier_bytes_bound(&self) -> u64 {
        self.identifier_bytes_bound
    }
    pub fn exact_shape(&self) -> bool {
        self.exact_shape
    }
    pub fn verify_source(&self, source: AbundanceSource<'_>) -> Result<()> {
        source.verify_identity(&self.logical, self.representation.as_ref())
    }
    /// Callers add the complete native import/pooling/fitting/output allowance;
    /// this request accounts for this source's decoder and private copy only.
    pub fn decoder_request(&self, source: AbundanceSource<'_>) -> Result<ResourceRequest> {
        self.verify_source(source)?;
        source.inspection_request()
    }
}
