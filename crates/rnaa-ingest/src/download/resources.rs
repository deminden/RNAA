//! Owned phase estimates; resource settings never enter source request identity.
use anyhow::{Context, Result};
use rnaa_storage::{
    Fence, ManifestArtifact,
    error::Condition,
    generations::GenerationMetadataPlan,
    resources::{DiskRequest, ResourceRequest},
};
use serde::{Serialize, de::DeserializeOwned};
use std::{
    fs::File,
    io::Read,
    path::{Path, PathBuf},
};
const MIB: u64 = 1024 * 1024;
// Typed checkpoints and transfer snapshots have fixed nesting even when
// their disk request arrays grow. Allow for two spaces per level, line
// endings and the enclosing manifest fields of a compact receipt.
const PRETTY_RECEIPT_FACTOR: u128 = 32;

pub(super) fn receipt_path(path: &Path) -> PathBuf {
    path.with_added_extension("rnaa-verified.json")
}

pub(super) fn receipt_cap(remote: &rnaa_storage::RemoteFile, target: &Path) -> Result<u64> {
    let descriptor = serde_json::to_vec(remote)?.len() as u128 + target.as_os_str().len() as u128;
    u64::try_from(4 * u128::from(MIB) + descriptor * 16)
        .context("download receipt allowance overflows")
}
pub(super) fn verify_request(metadata: u64, target: &Path) -> Result<ResourceRequest> {
    Ok(ResourceRequest::on_disk(
        1,
        // The worker still holds process and HTTP allocations after transfer.
        metadata
            .checked_mul(4)
            .and_then(|n| n.checked_add(32 * MIB))
            .context("download verification memory overflows")?,
        target.into(),
        metadata
            .checked_mul(2)
            .context("download receipt disk allowance overflows")?,
    ))
}
#[derive(Debug, Clone, Copy, Serialize)]
pub(super) struct PublicationPlan {
    pub model: &'static str,
    pub copy_bytes: u64,
    pub metadata_bytes: u64,
    pub memory_bytes: u64,
    #[serde(skip)]
    pub receipt_bytes: u64,
}
impl PublicationPlan {
    pub fn inspect(
        files: &[ManifestArtifact],
        run: &rnaa_storage::RunRecord,
        fastq: Option<[crate::fastq::FastqLimits; 2]>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let copy = files.iter().try_fold(0_u64, |n, f| {
            n.checked_add(f.bytes)
                .context("download publication bytes overflow")
        })?;
        let descriptors = serde_json::to_vec(run)?.len() as u128
            + files
                .iter()
                .map(|f| f.path.len() as u128 + f.checksum.len() as u128 + 256)
                .sum::<u128>();
        let receipt_bytes = files.iter().try_fold(0_u64, |sum, file| {
            fence.poll()?;
            let path = receipt_path(file.path());
            let receipt = path.symlink_metadata()?;
            if !receipt.is_file() {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "download receipt is not a regular file: {}",
                    path.display()
                )));
            }
            sum.checked_add(receipt.len())
                .context("download receipt sizes overflow")
        })?;
        let metadata = u64::try_from(
            64 * 1024 + u128::from(receipt_bytes) * PRETTY_RECEIPT_FACTOR + descriptors * 16,
        )
        .context("download publication metadata overflows")?;
        let scan = fastq
            .map(|limits| {
                crate::fastq::scan_memory_bytes(
                    limits,
                    run.library_layout == rnaa_storage::LibraryLayout::Paired,
                )
            })
            .transpose()?
            .unwrap_or(0);
        // Receipts stay live during decoding, but the scan and later payload
        // planning workspaces do not overlap.
        let memory = metadata
            .checked_mul(4)
            .and_then(|n| {
                n.checked_add(scan.max(GenerationMetadataPlan::DOWNLOAD_PROCESS_MEMORY_BYTES))
            })
            .context("download publication memory overflows")?;
        Ok(Self {
            model: "download-publication-v5",
            copy_bytes: copy,
            metadata_bytes: metadata,
            memory_bytes: memory,
            receipt_bytes,
        })
    }
    pub fn request(&self, generations: &Path, catalog: &Path) -> Result<ResourceRequest> {
        Ok(ResourceRequest::new(
            1,
            self.memory_bytes,
            vec![
                DiskRequest::new(
                    generations,
                    self.copy_bytes
                        .checked_add(self.metadata_bytes)
                        .context("download publication disk allowance overflows")?,
                ),
                DiskRequest::new(catalog, self.metadata_bytes),
            ],
        ))
    }
}
pub(super) fn read_json<T: DeserializeOwned>(path: &Path, remaining: &mut u64) -> Result<T> {
    let mut raw = Vec::new();
    File::open(path)?
        .take(remaining.checked_add(1).context("receipt cap overflows")?)
        .read_to_end(&mut raw)?;
    *remaining = remaining.checked_sub(raw.len() as u64).ok_or_else(|| {
        Condition::ResourceRefused.with_message("download receipt exceeds its metadata allowance")
    })?;
    Ok(serde_json::from_slice(&raw)?)
}
