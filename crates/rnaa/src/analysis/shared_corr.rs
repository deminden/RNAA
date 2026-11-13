//! Complete shared correlation science is copied into a new local generation.
use super::corr_contract::Contract;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectPaths,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::SharedResult,
};
use rnaa_stages::analysis_request::FrozenCorrelationRequest;
use std::path::PathBuf;
mod materialize;
mod source;
pub(super) use materialize::materialize;
pub(super) use source::find;
const BASE: u64 = 64 * 1024 * 1024;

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
    fn selected(&self, source: &SharedResult) -> Option<rnaa_core::ManifestArtifact> {
        // A selection matching every row legitimately leaves no private file.
        // Only the complete authenticated inventory may authorize a copied file.
        source
            .sealed_file(&self.corr.join("selected_matrix.h5"))
            .ok()
            .cloned()
    }
}
pub(super) struct CopyAdmission {
    cap: u64,
    _reservation: ResourceReservation,
}
pub(super) fn admit(
    source: SharedResult,
    frozen: &FrozenCorrelationRequest,
    contract: &Contract,
    paths: &ProjectPaths,
    db: &Database,
    resources: &ExecutionResources,
) -> Result<(SharedResult, CopyAdmission)> {
    let layout = SourcePaths::new(&source);
    let bytes = contract
        .data(&layout.corr, &source.head().subject)
        .iter()
        .try_fold(0u64, |n, path| {
            n.checked_add(source.artifact_path(path)?.bytes)
                .context("shared correlation output size overflow")
        })?;
    let selected = layout.selected(&source).map_or(0, |file| file.bytes);
    let mut metadata = source.artifact_path(&layout.manifest)?.bytes;
    for path in [
        contract
            .residualize
            .then(|| layout.corr.join("model_design.json")),
        contract
            .modules
            .then(|| layout.directory.join("module_fgsea_manifest.json")),
    ]
    .into_iter()
    .flatten()
    {
        metadata = metadata
            .checked_add(source.artifact_path(&path)?.bytes)
            .context("shared correlation metadata size overflow")?;
    }
    let cap = metadata
        .checked_add(frozen.descriptor_bytes())
        .and_then(|n| n.checked_mul(4))
        .and_then(|n| n.checked_add(65536))
        .context("shared correlation JSON cap overflow")?;
    let memory = cap
        .checked_mul(128)
        .and_then(|n| n.checked_add(frozen.memory_bytes()))
        .and_then(|n| n.checked_add(BASE))
        .context("shared correlation copy memory overflow")?;
    if memory
        .checked_add(source.retained_memory_bytes())
        .is_none_or(|n| n > resources.limits().memory_bytes)
    {
        bail!("shared correlation source and copy exceed available memory");
    }
    let request = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: memory,
        disks: vec![DiskRequest {
            path: paths.root.clone(),
            bytes: bytes
                .checked_add(selected)
                .and_then(|n| n.checked_add(cap.checked_mul(8)?))
                .context("shared correlation copy disk overflow")?,
        }],
    };
    let token = source.suspend()?;
    let mut claims = resources
        .reserve_bundle(
            vec![
                ("shared-corr.source", token.metadata_request()),
                ("shared-corr.copy", request),
            ],
            &|| db.check_job(),
        )?
        .into_iter();
    let source = token.resume(
        claims
            .next()
            .context("shared correlation metadata claim missing")?,
    )?;
    let reservation = claims
        .next()
        .context("shared correlation copy claim missing")?;
    Ok((
        source,
        CopyAdmission {
            cap,
            _reservation: reservation,
        },
    ))
}
