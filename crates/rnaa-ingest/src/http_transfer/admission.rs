//! Future-write windows and lifetime claims for a bounded HTTP request.
use super::{Transfer, blocks::Split, output::TransferOutput};
use anyhow::{Context, Result};
use rnaa_storage::error::{Need, needs};
use rnaa_storage::generations::GenerationMetadataPlan;
use rnaa_storage::resources::{
    Admission, DiskRequest, ExecutionResources, ReservationSnapshot, ResourceAdmissionError,
    ResourceRequest, ResourceReservation,
};
use std::path::Path;

const MIB: u64 = 1024 * 1024;
pub(super) const METADATA_BYTES: u64 = 4 * MIB;
const WINDOW_BYTES: u64 = 8 * MIB;

#[derive(Debug)]
pub(super) struct ReadmitLength(pub u64);
impl std::fmt::Display for ReadmitLength {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "HTTP size discovery requires readmission for {} total bytes",
            self.0
        )
    }
}
impl std::error::Error for ReadmitLength {}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct TransferExecution {
    model: String,
    max_pending_disk_bytes: u64,
    reservation: ReservationSnapshot,
    /// Absent from receipts of RNAA 0.8.1 and earlier.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub network: Option<super::Network>,
}

/// A transfer waits for the network. If it held a CPU, counting with all CPUs would have
/// to wait for the end of all downloads.
pub(super) fn request(path: &Path, future: u64) -> Result<ResourceRequest> {
    Ok(ResourceRequest::on_disk(
        0,
        GenerationMetadataPlan::DOWNLOAD_PROCESS_MEMORY_BYTES,
        path.into(),
        future
            .checked_add(METADATA_BYTES)
            .context("HTTP disk allowance overflows")?,
    ))
}

/// Extend the existing prefix-scan claim before copying any saved bytes.
pub(super) fn admit_prefix_copy(
    scan: &mut ResourceReservation,
    checkpoint: &Path,
    destination: &Path,
    bytes: u64,
) -> Result<bool> {
    let mut claim = request(checkpoint, 0)?;
    claim.disks.push(DiskRequest::new(destination, bytes));
    Ok(scan.try_resize(claim)?.is_none())
}

pub(super) struct TransferBudget<'a> {
    guard: ResourceReservation,
    path: &'a Path,
    publication_copy: Option<&'a Path>,
    end: u64,
    total: Option<u64>,
    maximum_pending: u64,
    /// Memory for blocks that arrive ahead of the writer.
    block_memory: u64,
}
impl<'a> TransferBudget<'a> {
    pub fn reserve(
        context: &ExecutionResources,
        path: &'a Path,
        start: u64,
        total: Option<u64>,
        publication_copy: Option<&'a Path>,
        output: Option<&mut TransferOutput>,
        control: &Transfer<'_>,
    ) -> Result<Self> {
        let future = Self::future(start, total)?;
        let mut publication_copy = publication_copy;
        let mut claim = transfer_request(path, future, publication_copy)?;
        let guard = if publication_copy.is_some() {
            match context.try_reserve("transfer", claim.clone())? {
                Admission::Granted(guard) => {
                    control.check_now()?;
                    guard
                }
                Admission::Wait(_) => {
                    if let Some(output) = output {
                        output.discard_publication_copy();
                    }
                    publication_copy = None;
                    claim = transfer_request(path, future, None)?;
                    context.reserve("transfer", claim.clone(), &control.timed_fence)?
                }
            }
        } else {
            context.reserve("transfer", claim.clone(), &control.timed_fence)?
        };
        Ok(Self {
            guard,
            path,
            publication_copy,
            end: start
                .checked_add(future)
                .context("HTTP window end overflows")?,
            total,
            maximum_pending: claim.disk_bytes()?,
            block_memory: 0,
        })
    }

    pub fn publication_copy(&self) -> Option<&Path> {
        self.publication_copy
    }

    fn future(written: u64, total: Option<u64>) -> Result<u64> {
        total.map_or(Ok(WINDOW_BYTES), |n| {
            n.checked_sub(written)
                .context("HTTP prefix exceeds total size")
        })
    }
    fn resize(&mut self, written: u64, total: Option<u64>) -> Result<bool> {
        let future = Self::future(written, total)?;
        let mut claim = transfer_request(self.path, future, self.publication_copy)?;
        claim.memory_bytes = claim
            .memory_bytes
            .checked_add(self.block_memory)
            .context("HTTP block memory overflows")?;
        let pending = claim.disk_bytes()?;
        if self
            .guard
            .try_resize(claim)
            .map_err(ResourceAdmissionError::new)?
            .is_some()
        {
            return Ok(false);
        }
        self.maximum_pending = self.maximum_pending.max(pending);
        self.end = written
            .checked_add(future)
            .context("HTTP window end overflows")?;
        self.total = total;
        Ok(true)
    }
    /// Reserve the block window for as many connections as currently fit.
    pub fn admit_parts(&mut self, split: Split, mut parts: usize) -> Result<usize> {
        while parts > 1 {
            if self.widen(split, parts)? {
                return Ok(parts);
            }
            parts /= 2;
        }
        Ok(1)
    }
    /// Reserve the block window for more connections, if it fits now. The
    /// largest window stays reserved, because its blocks can still be waiting.
    pub fn widen(&mut self, split: Split, parts: usize) -> Result<bool> {
        let extra = split.memory_bytes(parts).saturating_sub(self.block_memory);
        if extra == 0 {
            return Ok(true);
        }
        let mut claim = self.guard.snapshot().requested.clone();
        claim.memory_bytes = claim
            .memory_bytes
            .checked_add(extra)
            .context("HTTP block memory overflows")?;
        let granted = self
            .guard
            .try_resize(claim)
            .map_err(ResourceAdmissionError::new)?
            .is_none();
        if granted {
            self.block_memory += extra;
        }
        Ok(granted)
    }
    pub fn begin(&mut self, start: u64, total: Option<u64>) -> Result<()> {
        if !self.resize(start, total)? {
            // Unwind the response and guard before waiting for the discovered
            // complete size. A second request then runs under the full claim.
            if let Some(total) = total {
                return Err(ReadmitLength(total).into());
            }
            return Err(disk("HTTP initial write window lacks shared disk capacity"));
        }
        Ok(())
    }
    pub fn before_write(&mut self, written: u64, next: u64) -> Result<()> {
        if next > self.end && !self.resize(written, self.total)? {
            // Unknown-length growth cannot wait while retaining a response and
            // CPU/memory ownership. The caller saves its proven prefix and exits.
            return Err(disk(
                "HTTP write window cannot grow within shared disk capacity; saved prefix can be retried",
            ));
        }
        Ok(())
    }
    pub fn progress(&mut self, written: u64) -> Result<()> {
        if self.total.is_some() && !self.resize(written, self.total)? {
            return Err(disk(
                "HTTP remaining-write claim no longer fits the live policy",
            ));
        }
        Ok(())
    }
    pub fn finish(&mut self, written: u64) -> Result<()> {
        self.total = Some(written);
        self.progress(written)
    }
    pub fn execution(&self) -> TransferExecution {
        TransferExecution {
            model: "http-streaming-window-v1".into(),
            max_pending_disk_bytes: self.maximum_pending,
            reservation: self.guard.snapshot().clone(),
            network: None,
        }
    }
}

fn disk(message: &'static str) -> anyhow::Error {
    let refusal = needs(anyhow::anyhow!(message), Need::Resource("disk"));
    ResourceAdmissionError::new(refusal).into()
}

fn transfer_request(
    path: &Path,
    future: u64,
    publication_copy: Option<&Path>,
) -> Result<ResourceRequest> {
    let mut claim = request(path, future)?;
    if let Some(directory) = publication_copy.filter(|_| future > 0) {
        claim.disks.push(DiskRequest::new(directory, future));
    }
    Ok(claim)
}
