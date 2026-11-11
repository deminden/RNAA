//! Private frozen work state permits releasing large models between phases.
use super::*;
use anyhow::Context;
use rnaa_core::util::{json_pretty_encoding_checked, write_json_pretty_checked};
use std::io::BufReader;

pub struct FrozenCorrelationRequest {
    source: ManifestArtifact,
    inputs: Vec<ManifestArtifact>,
    memory_bytes: u64,
    descriptor_bytes: u64,
    digest: String,
}
impl AnalysisRequest<CorrOptions> {
    /// Caller holds preparation memory and promised disk until this consumes self.
    /// This is internal work state, never a public scientific descriptor.
    pub fn freeze_checked(
        self,
        path: &Path,
        maximum: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<FrozenCorrelationRequest> {
        let encoding = json_pretty_encoding_checked(&self, check)?;
        if encoding.bytes > maximum {
            bail!("frozen correlation request exceeds its admitted output limit");
        }
        let memory_bytes = encoding
            .bytes
            .checked_mul(128)
            .and_then(|n| n.checked_add(64 * 1024 * 1024))
            .context("frozen correlation request memory estimate overflow")?;
        let descriptor_bytes = self.publication_metadata_bytes(check)?;
        let digest = self.request.digest()?;
        write_json_pretty_checked(path, &self, Some(maximum), check)?;
        let source = ManifestArtifact::snapshot_exact_checked(
            "FROZEN_CORRELATION_REQUEST",
            path,
            encoding.bytes,
            check,
        )?;
        if source.checksum != encoding.sha256 {
            bail!("frozen request encoding changed while writing");
        }
        Ok(FrozenCorrelationRequest {
            source,
            inputs: self.inputs,
            memory_bytes,
            descriptor_bytes,
            digest,
        })
    }
}
impl FrozenCorrelationRequest {
    pub fn inputs(&self) -> &[ManifestArtifact] {
        &self.inputs
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn descriptor_bytes(&self) -> u64 {
        self.descriptor_bytes
    }
    pub fn digest(&self) -> &str {
        &self.digest
    }
    /// Caller admits memory_bytes() before decoding and retains it through use.
    pub fn load_checked(
        &self,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        if !self.source.matches_file_checked(check)? {
            bail!("frozen correlation request changed before loading");
        }
        let mut input = BufReader::with_capacity(64 * 1024, self.source.reader_checked(check)?);
        let request: AnalysisRequest<CorrOptions> = serde_json::from_reader(&mut input)?;
        input.into_inner().finish()?;
        if request.request.digest()? != self.digest || request.inputs != self.inputs {
            bail!("frozen correlation request differs after decoding");
        }
        Ok(request)
    }
    pub fn remove_checked(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        if !self.source.matches_file_checked(check)? {
            bail!("frozen correlation request changed before removal");
        }
        std::fs::remove_file(&self.source.path)?;
        Ok(())
    }
}
