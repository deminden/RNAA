//! Admit the complete abundance bundle before retaining imported numerical data.
use super::{converted_matrix as admission, de_resources::Estimate};
#[cfg(test)]
mod tests;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectPaths,
    generations::representations::{
        RepresentationMetadataPlan, RepresentationReadOutcome, RepresentationReadPlan,
        RepresentationReadView, RepresentationReadWait,
    },
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};
use rnaa_stages::abundance_source::{AbundanceInputPlan, AbundanceSource, AbundanceSources};
use std::{collections::BTreeMap, path::Path, sync::Arc, time::Instant};

/// A missing view means an explicitly planned original, never a failed lookup.
pub(super) struct Sources<'a> {
    inputs: &'a [ManifestArtifact],
    views: Vec<Option<Box<RepresentationReadView<'a>>>>,
}
impl<'a> Sources<'a> {
    pub fn original(inputs: &'a [ManifestArtifact]) -> Self {
        Self {
            inputs,
            views: Vec::new(),
        }
    }
}
impl AbundanceSources for Sources<'_> {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>> {
        let index = self
            .inputs
            .iter()
            .position(|input| input == logical)
            .context("DE abundance is absent from the frozen scientific witnesses")?;
        if !logical.kind.starts_with("ABUNDANCE:") {
            bail!("DE source resolver requires an abundance witness");
        }
        match self.views.get(index).and_then(Option::as_deref) {
            Some(view) => Ok(AbundanceSource::Converted { logical, view }),
            None => Ok(AbundanceSource::Original(logical)),
        }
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
enum Selected<T> {
    Ready(T),
    Busy(RepresentationReadWait),
}
enum Attempt<T> {
    Ready(admission::Retained<T>),
    Busy(RepresentationReadWait, ResourceReservation),
}

impl Inputs<'_> {
    fn choices(
        &self,
        reader: Option<&rnaa_core::generations::representations::RepresentationReadSession>,
    ) -> Result<Vec<Option<RepresentationReadPlan>>> {
        self.inputs
            .iter()
            .map(|input| {
                self.db.check_job()?;
                if input.kind.starts_with("ABUNDANCE:")
                    && let Some(reader) = reader
                {
                    reader.plan_selection_for_path(&std::fs::canonicalize(&input.path)?, &|| {
                        self.db.check_job()
                    })
                } else {
                    Ok(None)
                }
            })
            .collect()
    }

    /// All exclusions are acquired before any imported data can exist. On Busy,
    /// the entire vector and session drop before the caller shrinks and waits.
    fn selected<T>(
        &self,
        metadata: Option<RepresentationMetadataPlan>,
        work: &Arc<ResourceReservation>,
        digest: &str,
        run: impl FnOnce(&Sources<'_>) -> Result<T>,
    ) -> Result<Selected<T>> {
        if self.db.representation_read_metadata_plan()? != metadata {
            bail!("DE representation catalog changed during admission; retry");
        }
        let reader = metadata
            .map(|metadata| {
                self.db
                    .representation_read_session(metadata, work.clone(), &|| self.db.check_job())?
                    .context("DE representation project became busy; retry")
            })
            .transpose()?;
        let choices = self.choices(reader.as_ref())?;
        if admission::fingerprint(&choices, self.db)? != digest {
            bail!("DE abundance source selection changed during admission; retry");
        }
        let mut views = Vec::with_capacity(self.inputs.len());
        for choice in choices {
            let view = if let Some(choice) = choice {
                match reader
                    .as_ref()
                    .context("DE reader missing")?
                    .select_plan(&choice, &|| self.db.check_job())?
                {
                    RepresentationReadOutcome::Ready(view) => Some(view),
                    RepresentationReadOutcome::Busy(key) => return Ok(Selected::Busy(key)),
                    RepresentationReadOutcome::Unavailable => {
                        bail!("mandatory DE abundance representation unavailable")
                    }
                }
            } else {
                None
            };
            views.push(view);
        }
        let sources = Sources {
            inputs: self.inputs,
            views,
        };
        let output = run(&sources)?;
        for input in self
            .inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
        {
            sources.source(input)?.verify(&|| self.db.check_job())?;
        }
        Ok(Selected::Ready(output))
    }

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

    fn complete(
        &self,
        metadata: Option<RepresentationMetadataPlan>,
        request: ResourceRequest,
    ) -> Result<ResourceRequest> {
        admission::with_control(
            match metadata {
                Some(metadata) => metadata.with_work(request)?,
                None => request,
            },
            self.control,
            self.paths,
        )
    }

    fn attempt<T>(
        &self,
        retry: &mut admission::RetryState,
        execute: &mut Option<impl FnOnce(&Sources<'_>, &ResourceReservation) -> Result<T>>,
    ) -> Result<Attempt<T>> {
        let previous = retry.work.take();
        let budget = &mut retry.budget;
        let selection = &mut retry.selection;
        let metadata = self.db.representation_read_metadata_plan()?;
        let catalog = metadata.map_or(
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 1024 * 1024,
                disks: vec![],
            },
            |metadata| metadata.request(),
        );
        let request = admission::with_control(catalog, self.control, self.paths)?;
        let work = if let Some(work) = previous {
            admission::readmit(work, request, self.control, self.paths, self.db, budget)?
        } else {
            Arc::new(admission::claim(
                self.resources,
                "DE source catalog",
                request,
                self.db,
                budget,
            )?)
        };
        let reader = metadata
            .map(|metadata| {
                self.db
                    .representation_read_session(metadata, work.clone(), &|| self.db.check_job())?
                    .context("DE representation project is busy; retry")
            })
            .transpose()?;
        let choices = self.choices(reader.as_ref())?;
        let digest = admission::fingerprint(&choices, self.db)?;
        selection.observe(Some(&digest))?;
        let decoder = decoder_request(self.inputs, &choices)?;
        let inspection = self.complete(metadata, decoder.clone())?;
        drop(choices);
        drop(reader);
        let work = admission::readmit(
            admission::unwrap(work)?,
            inspection,
            self.control,
            self.paths,
            self.db,
            budget,
        )?;
        let planned = self.selected(metadata, &work, &digest, |sources| {
            let plan = self.plan(sources)?;
            let digest = admission::fingerprint(&plan, self.db)?;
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
            Ok((digest, self.complete(metadata, request)?))
        })?;
        let Selected::Ready((plan_digest, request)) = planned else {
            let Selected::Busy(key) = planned else {
                unreachable!()
            };
            return Ok(Attempt::Busy(key, admission::unwrap(work)?));
        };
        self.db.append_event(
            self.stage,
            None,
            "abundance input resources planned",
            serde_json::json!({"memory_bytes": request.memory_bytes}),
        )?;
        let work = admission::readmit(
            admission::unwrap(work)?,
            request,
            self.control,
            self.paths,
            self.db,
            budget,
        )?;
        let result = self.selected(metadata, &work, &digest, |sources| {
            let plan = self.plan(sources)?;
            if admission::fingerprint(&plan, self.db)? != plan_digest {
                bail!("DE abundance shape/resource plan changed before execution; retry");
            }
            self.db.append_event(self.stage, None, "abundance input resources admitted",
                serde_json::json!({"memory_bytes":work.snapshot().requested.memory_bytes,
                    "conversions":sources.views.iter().flatten().map(|view| view.plan().provenance()).collect::<Vec<_>>(),
                    "estimate":plan.estimate}))?;
            execute.take().context("DE native computation already consumed")?(sources, &work)
        })?;
        match result {
            Selected::Ready(value) => Ok(Attempt::Ready(admission::Retained {
                value,
                work: admission::unwrap(work)?,
            })),
            Selected::Busy(key) => Ok(Attempt::Busy(key, admission::unwrap(work)?)),
        }
    }

    pub fn run<T>(
        &self,
        execute: impl FnOnce(&Sources<'_>, &ResourceReservation) -> Result<T>,
    ) -> Result<admission::Retained<T>> {
        let mut retry = admission::RetryState::new(self.resources.timeout());
        let mut execute = Some(execute);
        loop {
            match self.attempt(&mut retry, &mut execute)? {
                Attempt::Ready(output) => return Ok(output),
                Attempt::Busy(key, mut work) => {
                    if work
                        .try_resize(admission::with_control(
                            key.request(),
                            self.control,
                            self.paths,
                        )?)?
                        .is_some()
                    {
                        bail!("DE abundance wait retained full computation capacity");
                    }
                    self.db.append_event(
                        self.stage,
                        None,
                        "abundance input blob wait",
                        serde_json::json!({"memory_bytes":work.snapshot().requested.memory_bytes}),
                    )?;
                    let mut waiting = None;
                    loop {
                        self.db.check_job()?;
                        if let Some(started) = waiting {
                            retry.budget.check(started)?;
                        }
                        if key.available(&|| self.db.check_job())? {
                            retry.budget.finish(waiting)?;
                            break;
                        }
                        let started = *waiting.get_or_insert_with(Instant::now);
                        retry.budget.check(started)?;
                        std::thread::sleep(std::time::Duration::from_millis(25));
                    }
                    // A later catalog-capacity wait still owns this frame.
                    retry.work = Some(work);
                }
            }
        }
    }
}

/// Pins coexist for every run, but decoders and their private files are visited
/// serially. Sum pin promises and take the largest active decoder per location.
fn decoder_request(
    inputs: &[ManifestArtifact],
    choices: &[Option<RepresentationReadPlan>],
) -> Result<ResourceRequest> {
    let mut request = Estimate::inspection_request(inputs)?;
    request.cpu_threads = 1;
    let mut scratch = request
        .disks
        .drain(..)
        .map(|disk| (disk.path, disk.bytes))
        .collect::<BTreeMap<_, _>>();
    for (input, choice) in inputs.iter().zip(choices) {
        if !input.kind.starts_with("ABUNDANCE:") {
            continue;
        }
        let decoder = if let Some(choice) = choice {
            request.disks.extend(choice.pin_request().disks);
            let mut decoder = rnaa_stages::format_conversion::projection::request(choice)?;
            // projection includes pins first, followed by one private copy.
            let copy = decoder
                .disks
                .pop()
                .context("DE decoder private-copy request missing")?;
            decoder.disks = vec![copy];
            decoder
        } else {
            AbundanceSource::Original(input).inspection_request()?
        };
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
