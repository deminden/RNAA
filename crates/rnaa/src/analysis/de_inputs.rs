//! Admit the complete abundance bundle before retaining imported numerical data.
use super::de_resources::Estimate;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectPaths,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    util::json_size_checked,
};
use rnaa_stages::abundance_source::{AbundanceInputPlan, AbundanceSource, AbundanceSources};
use std::{collections::BTreeMap, path::Path};

/// Owned output whose fields drop before the reservation that admitted them.
pub(super) struct Retained<T> {
    pub value: T,
    #[allow(dead_code)]
    pub work: ResourceReservation,
}

/// Retained control memory for a serialized request held through fitting.
pub(super) fn control_bytes(value: &impl serde::Serialize, db: &Database) -> Result<u64> {
    json_size_checked(value, &|| db.check_job())?
        .checked_mul(128)
        .and_then(|n| n.checked_add(1024 * 1024))
        .context("DE retained control memory overflow")
}

/// Every DE abundance input is read from its original quantification artifact.
pub(super) struct Sources<'a> {
    inputs: &'a [ManifestArtifact],
}
impl<'a> Sources<'a> {
    pub fn original(inputs: &'a [ManifestArtifact]) -> Self {
        Self { inputs }
    }
}
impl AbundanceSources for Sources<'_> {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>> {
        if !self.inputs.contains(logical) {
            bail!("DE abundance is absent from the frozen scientific witnesses");
        }
        if !logical.kind.starts_with("ABUNDANCE:") {
            bail!("DE source resolver requires an abundance witness");
        }
        Ok(AbundanceSource::Original(logical))
    }
}

pub(super) struct Inputs<'a> {
    pub inputs: &'a [ManifestArtifact],
    pub shape: super::de_request::Shape,
    pub contrasts: usize,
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
#[derive(serde::Serialize)]
struct Plan {
    estimate: Estimate,
    inputs: Vec<AbundanceInputPlan>,
}

impl Inputs<'_> {
    fn plan(&self, sources: &Sources<'_>) -> Result<Plan> {
        let (estimate, inputs) = Estimate::capture_with_sources(
            self.inputs,
            self.shape.samples,
            self.contrasts,
            self.shape.pooling,
            sources,
            &|| self.db.check_job(),
        )?;
        Ok(Plan { estimate, inputs })
    }

    fn with_control(&self, mut request: ResourceRequest) -> Result<ResourceRequest> {
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.control)
            .context("DE input and control memory overflow")?;
        request.disks.push(DiskRequest {
            path: self.paths.root.clone(),
            bytes: 64 * 1024,
        });
        Ok(request)
    }

    /// Inspect under a decoder-sized claim, then admit the full import and fit
    /// before any numerical data is retained.
    pub fn run<T>(
        &self,
        execute: impl FnOnce(&Sources<'_>, &ResourceReservation) -> Result<T>,
    ) -> Result<Retained<T>> {
        let check = || self.db.check_job();
        let sources = Sources::original(self.inputs);
        let decoder = decoder_request(self.inputs)?;
        let inspection = self.resources.reserve(
            "DE input inspection",
            self.with_control(decoder.clone())?,
            &check,
        )?;
        let plan = self.plan(&sources)?;
        let mut request = plan.estimate.request(self.output);
        request.cpu_threads = self.threads.max(1) as u64;
        request.memory_bytes = request
            .memory_bytes
            .checked_add(decoder.memory_bytes)
            .context("DE fit and abundance decoder memory overflow")?;
        request.disks.extend(decoder.disks);
        if let Some(shared) = self.shared {
            request.disks.push(DiskRequest {
                path: shared.into(),
                bytes: 16 * 1024 * 1024,
            });
        }
        let request = self.with_control(request)?;
        self.db.append_event(
            self.stage,
            None,
            "abundance input resources planned",
            serde_json::json!({"memory_bytes": request.memory_bytes}),
        )?;
        drop(inspection);
        let work = self.resources.reserve("DE fit", request, &check)?;
        self.db.append_event(
            self.stage,
            None,
            "abundance input resources admitted",
            serde_json::json!({"memory_bytes": work.snapshot().requested.memory_bytes,
                "estimate": plan.estimate}),
        )?;
        let value = execute(&sources, &work)?;
        for input in self
            .inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
        {
            sources.source(input)?.verify(&check)?;
        }
        Ok(Retained { value, work })
    }
}

/// Decoders and their private files are visited serially: take the largest
/// active decoder per location.
fn decoder_request(inputs: &[ManifestArtifact]) -> Result<ResourceRequest> {
    let mut request = Estimate::inspection_request(inputs)?;
    request.cpu_threads = 1;
    let mut scratch = request
        .disks
        .drain(..)
        .map(|disk| (disk.path, disk.bytes))
        .collect::<BTreeMap<_, _>>();
    for input in inputs {
        if !input.kind.starts_with("ABUNDANCE:") {
            continue;
        }
        let decoder = AbundanceSource::Original(input).inspection_request()?;
        request.memory_bytes = request.memory_bytes.max(decoder.memory_bytes);
        for disk in decoder.disks {
            scratch
                .entry(disk.path)
                .and_modify(|bytes| *bytes = (*bytes).max(disk.bytes))
                .or_insert(disk.bytes);
        }
    }
    request.disks.extend(
        scratch
            .into_iter()
            .map(|(path, bytes)| DiskRequest { path, bytes }),
    );
    Ok(request)
}
