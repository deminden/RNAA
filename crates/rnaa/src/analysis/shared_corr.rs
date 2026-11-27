//! Complete shared correlation science is copied into a new local generation.
use super::corr_contract::Contract;
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_stages::analysis_request::FrozenCorrelationRequest;
use rnaa_storage::{ArtifactKind, ManifestArtifact, shared_store::SharedResult};
use std::path::PathBuf;
mod materialize;
mod source;
pub(super) use materialize::materialize;
pub(super) use source::find;

struct SourcePaths {
    corr: PathBuf,
    directory: PathBuf,
    manifest: PathBuf,
    descriptor: PathBuf,
}
impl SourcePaths {
    fn new(source: &SharedResult) -> Self {
        let head = source.head();
        let corr = head.payload_path.join("corr");
        let directory = corr.join(&head.subject);
        Self {
            manifest: head
                .payload_path
                .join("manifests/corr")
                .join(format!("{}.json", head.subject)),
            descriptor: directory.join("rnaa_corr_request.json"),
            corr,
            directory,
        }
    }
    fn selection_path(&self) -> PathBuf {
        self.corr.join("selected_matrix.h5")
    }

    fn selected<'a>(&self, source: &'a SharedResult) -> Option<&'a ManifestArtifact> {
        source
            .artifact(ArtifactKind::SelectedMatrix)
            .ok()
            .filter(|file| std::path::Path::new(&file.path) == self.selection_path())
    }
}
use super::reuse::{CopyAdmission, CopyRequest};

pub(super) fn admit(
    ctx: StageCtx<'_>,
    source: SharedResult,
    frozen: &FrozenCorrelationRequest,
    contract: &Contract,
    verification_memory_bytes: u64,
) -> Result<(SharedResult, CopyAdmission)> {
    let layout = SourcePaths::new(&source);
    let subject = &source.head().subject;
    let bytes = super::reuse::artifact_bytes(
        &source,
        contract
            .data_outputs(&layout.corr, subject)
            .map(|(_, path)| path),
    )?;
    let selected = layout.selected(&source).map_or(0, |file| file.bytes);
    let metadata = super::reuse::artifact_bytes(
        &source,
        contract
            .metadata(&layout.corr, subject)
            .chain([layout.manifest]),
    )?;
    let json_bytes = metadata
        .checked_add(frozen.descriptor_bytes())
        .context("shared correlation JSON cap overflow")?;
    // Source documents and the frozen request are decoded. The larger cap
    // is for streamed output, and the catalog claim includes process memory.
    let memory = json_bytes
        .checked_mul(128)
        .and_then(|n| n.checked_add(frozen.decoded_memory_bytes()))
        .and_then(|n| n.checked_add(verification_memory_bytes))
        .context("shared correlation copy memory overflow")?;
    super::reuse::admit_copy(
        ctx,
        source,
        json_bytes,
        bytes
            .checked_add(selected)
            .context("shared correlation copy disk overflow")?,
        memory,
        None,
    )
}
