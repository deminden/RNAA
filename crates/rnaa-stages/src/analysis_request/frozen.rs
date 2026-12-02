//! Private frozen work state permits releasing large models between phases.
use super::*;
use anyhow::Context;
use rnaa_storage::shared_store::SharedResultKey;
use std::marker::PhantomData;

/// Correlation retains its public name while normalization/DE share the same
/// authenticated private storage without retaining a decoded numerical model.
pub type FrozenCorrelationRequest = FrozenAnalysisRequest<CorrOptions>;

const MEMORY_BASE: u64 = 64 * 1024 * 1024;
const MEMORY_PER_BYTE: u64 = 128;

pub struct FrozenAnalysisRequest<P> {
    source: ManifestArtifact,
    inputs: Vec<ManifestArtifact>,
    decoded_memory_bytes: u64,
    descriptor_bytes: u64,
    key: SharedResultKey,
    parameter_type: PhantomData<fn() -> P>,
}
impl<P: Serialize> AnalysisRequest<P> {
    /// Caller holds preparation memory and promised disk until this consumes self.
    /// This is internal work state, never a public scientific descriptor.
    pub fn freeze_checked(
        self,
        path: &Path,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<FrozenAnalysisRequest<P>> {
        let maximum = maximum.min((u64::MAX - MEMORY_BASE) / MEMORY_PER_BYTE);
        let descriptor_bytes = self.publication_metadata_bytes(fence)?;
        let key = SharedResultKey::from_request(&self.request)?;
        let source = ManifestArtifact::write_json_checked(
            "FROZEN_ANALYSIS_REQUEST",
            path,
            &self,
            Some(maximum),
            fence,
        )
        .context("failed to freeze analysis request")?;
        let decoded_memory_bytes = source.bytes * MEMORY_PER_BYTE;
        Ok(FrozenAnalysisRequest {
            source,
            inputs: self.inputs,
            decoded_memory_bytes,
            descriptor_bytes,
            key,
            parameter_type: PhantomData,
        })
    }
}
impl<P> FrozenAnalysisRequest<P> {
    pub fn inputs(&self) -> &[ManifestArtifact] {
        &self.inputs
    }

    /// Receipts for copies and private request data placed in this generation.
    pub fn payload_witnesses<'a>(
        &'a self,
        root: &'a Path,
    ) -> impl Iterator<Item = &'a ManifestArtifact> {
        self.inputs
            .iter()
            .chain(std::iter::once(&self.source))
            .filter(move |file| Path::new(&file.path).starts_with(root))
    }

    pub fn memory_bytes(&self) -> u64 {
        MEMORY_BASE + self.decoded_memory_bytes
    }
    /// Incremental decoded data when a simultaneous claim covers the process.
    pub fn decoded_memory_bytes(&self) -> u64 {
        self.decoded_memory_bytes
    }
    pub fn descriptor_bytes(&self) -> u64 {
        self.descriptor_bytes
    }
    pub fn digest(&self) -> &str {
        self.key.digest()
    }
    pub fn result_key(&self) -> &SharedResultKey {
        &self.key
    }
    pub fn remove_checked(&self, fence: &Fence<'_>) -> Result<()> {
        self.source
            .require_current(fence, "frozen analysis request changed before removal")?;
        fence.check_now()?;
        std::fs::remove_file(&self.source.path)?;
        Ok(())
    }
}
impl<P: Serialize + serde::de::DeserializeOwned> FrozenAnalysisRequest<P> {
    /// Decode work for its last consumer, then recheck the file before unlinking it.
    pub fn load_and_remove(&self, fence: &Fence<'_>) -> Result<AnalysisRequest<P>> {
        let request = self.load_checked(fence)?;
        self.remove_checked(fence)?;
        Ok(request)
    }

    /// Caller admits memory_bytes() before decoding and retains it through use.
    pub fn load_checked(&self, fence: &Fence<'_>) -> Result<AnalysisRequest<P>> {
        let request: AnalysisRequest<P> =
            self.source.read_json_checked(fence)?.ok_or_else(|| {
                Condition::InputChanged.with_message("invalid frozen analysis request")
            })?;
        if request.request.digest()? != self.key.digest() || request.inputs != self.inputs {
            return Err(Condition::InputChanged
                .with_message("frozen analysis request differs after decoding"));
        }
        Ok(request)
    }
}
