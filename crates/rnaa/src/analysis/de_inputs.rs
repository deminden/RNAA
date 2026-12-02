//! Admit the complete abundance bundle before retaining imported numerical data.
use super::de_resources::{Estimate, PROCESS_MEMORY_BYTES};
use anyhow::{Context, Result, anyhow};
use rnaa_stages::abundance;
use rnaa_storage::{
    Database, ManifestArtifact, ProjectPaths,
    error::{Condition, tag},
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    util::json_size_checked,
};
use std::path::Path;

#[derive(Clone, Copy)]
pub(super) struct Shape {
    pub samples: usize,
    pub pooling: usize,
}

/// Retained control memory for a serialized request held through fitting.
pub(super) fn control_bytes(
    value: &impl serde::Serialize,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<u64> {
    json_size_checked(value, fence)?
        .checked_mul(128)
        .and_then(|n| n.checked_add(1024 * 1024))
        .context("DE retained control memory overflow")
}

fn extend_for_shrinkage(
    held: &mut ResourceReservation,
    required: u64,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<bool> {
    let mut request = held.snapshot().requested.clone();
    if request.memory_bytes >= required {
        return Ok(false);
    }
    fence.check_now()?;
    request.memory_bytes = required;
    let limit = held.snapshot().limits.memory_bytes;
    if required > limit {
        return Err(tag(
            anyhow!("DE shrinkage requires {required} bytes with a {limit}-byte memory limit"),
            Condition::ResourceRefused,
        ));
    }
    let wait = held.try_resize(request)?;
    fence.check_now()?;
    if let Some(wait) = wait {
        return Err(tag(
            anyhow!(
                "DE shrinkage needs {} {}, with {} available",
                wait.requested,
                wait.resource,
                wait.available,
            ),
            Condition::ResourceRefused,
        ));
    }
    Ok(true)
}

pub(super) struct Inputs<'a> {
    pub inputs: &'a [ManifestArtifact],
    pub shape: Shape,
    pub contrasts: usize,
    pub lrt: bool,
    pub control: u64,
    pub output: &'a Path,
    pub shared: Option<&'a Path>,
    pub stage: &'a str,
    pub db: &'a Database,
    pub paths: &'a ProjectPaths,
    pub resources: &'a ExecutionResources,
    /// CPU threads admitted for import and fitting.
    pub threads: usize,
}
impl Inputs<'_> {
    fn with_control(&self, mut request: ResourceRequest) -> Result<ResourceRequest> {
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.control)
            .context("DE input and control memory overflow")?;
        request
            .disks
            .push(DiskRequest::new(self.paths.root.clone(), 64 * 1024));
        Ok(request)
    }

    /// Inspect under a decoder-sized claim, then admit the full import and fit
    /// before any numerical data is retained.
    pub fn run<T>(
        &self,
        fence: &rnaa_storage::Fence<'_>,
        execute: impl FnOnce(u64, &mut dyn FnMut(u64) -> Result<()>) -> Result<T>,
    ) -> Result<T> {
        let inspection_bytes = Estimate::inspection_bytes(self.inputs)?
            .checked_add(PROCESS_MEMORY_BYTES)
            .context("DE inspection memory overflow")?;
        let inspection = self.resources.reserve(
            "DE input inspection",
            self.with_control(ResourceRequest::compute(1, inspection_bytes))?,
            fence,
        )?;
        let estimate = Estimate::capture(
            self.inputs,
            self.shape.samples,
            self.contrasts,
            self.shape.pooling,
            self.threads,
            fence,
        )?;
        let mut request = estimate.request(self.output);
        request.cpu_threads = self.threads.max(1) as u64;
        let decoder = Estimate::decoder_bytes(self.inputs)?;
        request.memory_bytes = request
            .memory_bytes
            .checked_add(decoder)
            .and_then(|bytes| {
                bytes.checked_add(if self.lrt {
                    estimate.lrt_memory_bytes
                } else {
                    0
                })
            })
            .context("DE fit and abundance decoder memory overflow")?;
        if let Some(shared) = self.shared {
            request
                .disks
                .push(DiskRequest::new(shared, 16 * 1024 * 1024));
        }
        let request = self.with_control(request)?;
        self.db.append_event(
            self.stage,
            None,
            "abundance input resources planned",
            serde_json::json!({"memory_bytes": request.memory_bytes}),
        )?;
        drop(inspection);
        let mut work = self.resources.reserve("DE fit", request, fence)?;
        let memory_bytes = work.snapshot().requested.memory_bytes;
        self.db.append_event(
            self.stage,
            None,
            "abundance input resources admitted",
            serde_json::json!({"memory_bytes": memory_bytes, "estimate": estimate}),
        )?;
        let value = execute(memory_bytes, &mut |additional| {
            let required = memory_bytes
                .checked_add(additional)
                .context("DE fit and shrinkage memory overflow")?;
            if extend_for_shrinkage(&mut work, required, fence)? {
                self.db.append_event(
                    self.stage,
                    None,
                    "shrinkage resources extended",
                    serde_json::json!({ "memory_bytes": required, "shrinkage_bytes": additional }),
                )?;
            }
            Ok(())
        })?;
        for input in self
            .inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
        {
            abundance::verify(input, fence)?;
        }
        Ok(value)
    }
}
