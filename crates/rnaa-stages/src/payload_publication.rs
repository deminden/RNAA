//! End producer work before separately admitted final payload publication.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact, ProjectConfig, ProjectPaths,
    generations::{Generation, GenerationHead, OutputGroup},
    util::now_rfc3339,
};
use rnaa_core::{
    resources::{Admission, DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::SharedStore,
};
use serde_json::json;
use std::{collections::BTreeMap, fs, path::PathBuf};
use std::{
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
mod contract;
use contract::Contract;
pub(crate) mod locations;
pub(crate) mod views;

mod planning;
use planning::Plan;
#[cfg(all(test, unix))]
mod tests;

pub struct Prepared {
    pub db: Database,
    pub records: Vec<ArtifactRecord>,
    views: Option<views::PreparedViews>,
    _work: Arc<ResourceReservation>,
    _control: ResourceReservation,
    locations: Vec<locations::Location>,
    head: GenerationHead,
}
impl Prepared {
    pub fn validate(&self) -> Result<()> {
        for location in &self.locations {
            location.validate()?;
        }
        Ok(())
    }
    pub fn allowance(&self) -> Arc<ResourceReservation> {
        self._work.clone()
    }
    pub fn register(&self, db: &Database) -> Result<()> {
        self.validate()?;
        if db.path() != self.db.path() || db.project_id() != self.db.project_id() {
            bail!("payload registration belongs to another project");
        }
        db.check_job_attempt(&self.head.attempt_id)?;
        if let Some(views) = &self.views {
            views.register(db)?;
        }
        self.validate()
    }
    pub fn finish(&self) -> Result<()> {
        self.validate()?;
        if let Some(views) = &self.views {
            views.finish()?;
        }
        self.validate()
    }
}
struct WaitBudget {
    spent: Duration,
    limit: Duration,
}
impl WaitBudget {
    fn remaining(&self) -> Result<Duration> {
        if self.spent >= self.limit {
            bail!("payload publication capacity/blob wait budget exhausted; retry");
        }
        Ok(self.limit - self.spent)
    }
    fn wait(&mut self, attempt: Instant, check: &impl Fn() -> Result<()>) -> Result<()> {
        check()?;
        self.spent += attempt.elapsed();
        let remaining = self.remaining()?;
        let started = Instant::now();
        std::thread::sleep(Duration::from_millis(25).min(remaining));
        check()?;
        self.spent += started.elapsed();
        self.remaining().map(|_| ())
    }
}

/// The outputs to publish and the claims their publication runs under.
pub struct Payload<'a> {
    pub outputs: &'a [(ArtifactKind, PathBuf)],
    pub resources: &'a ExecutionResources,
    /// Producer claims: the first covers inspection and the control frame.
    pub claims: Vec<ResourceReservation>,
    pub control_bytes: u64,
}

/// The first initial claim covers bounded inspection and the retained control
/// frame; extra claims may supply its CPU. All producer claims end before final
/// capacity/blob waits. The policy callback uses the provided full allowance;
/// acquiring another CPU allowance inside it would deadlock a one-CPU consumer.
pub fn prepare(
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    payload: Payload<'_>,
    check: &impl Fn() -> Result<()>,
    validate_policy: &impl Fn(&Database, &Arc<ResourceReservation>) -> Result<()>,
) -> Result<Prepared> {
    let Payload {
        outputs,
        resources,
        claims: mut initial,
        control_bytes,
    } = payload;
    let contract = Contract::new(generation.head().output_group)?;
    let project_root = fs::canonicalize(&paths.root)?;
    if fs::canonicalize(
        db.path()
            .parent()
            .context("payload project database has no root")?,
    )? != project_root
        || generation.head().payload_path
            != project_root
                .join(".rnaa_generations")
                .join(&generation.head().generation_id)
                .join("payload")
    {
        bail!("payload generation, paths and database belong to different projects");
    }
    let mut build = if initial.is_empty() {
        None
    } else {
        Some(initial.remove(0))
    }
    .context("payload initial inspection allowance missing")?;
    db.check_job_attempt(&generation.head().attempt_id)?;
    db.check_job_scope(&generation.head().stage, contract.run(generation.head()))?;
    if build.snapshot().requested.memory_bytes < 64 * 1024 * 1024
        || !initial
            .iter()
            .chain(std::iter::once(&build))
            .any(|r| r.snapshot().requested.cpu_threads > 0)
        || initial.iter().chain(std::iter::once(&build)).any(|r| {
            r.snapshot().owner.attempt_id != generation.head().attempt_id
                || !(r.snapshot().owner.stage == generation.head().stage
                    || r.snapshot()
                        .owner
                        .stage
                        .starts_with(&format!("{}.", generation.head().stage)))
                || r.pool_root() != resources.pool().root()
                || r.snapshot().owner.project_root != project_root
        })
    {
        bail!("payload final inspection requires its build allowance");
    }
    let project = locations::Location::capture(&paths.root)?;
    if build.snapshot().owner.project_root != project.path() {
        bail!("payload publication build allowance belongs to another project");
    }
    let container_location = locations::Location::capture(
        generation
            .head()
            .payload_path
            .parent()
            .context("payload generation container missing")?,
    )?;
    let payload_location = locations::Location::capture(&generation.head().payload_path)?;
    let shared = SharedStore::configured_root(&config.storage.shared_root, &paths.root)
        .map(|path| locations::Location::capture(&path))
        .transpose()?;
    let mut plan = Plan::capture(db, generation, paths, outputs, shared.is_some(), check)?;
    let control_bytes = (serde_json::to_vec(&plan.views)?.len() as u64)
        .checked_mul(64)
        .and_then(|n| n.checked_add(control_bytes))
        .and_then(|n| n.checked_add(128 * 1024))
        .context("payload publication control overflow")?;
    let thin = ResourceRequest {
        cpu_threads: 0,
        memory_bytes: control_bytes,
        disks: vec![DiskRequest {
            path: paths.root.clone(),
            bytes: 256 * 1024,
        }],
    };
    if thin.memory_bytes > build.snapshot().requested.memory_bytes {
        bail!("payload retained control exceeds its build allowance");
    }
    if build.try_resize(thin)?.is_some() {
        bail!("payload build allowance could not shrink to its control frame");
    }
    // All native/copy CPU and additional decoded-metadata claims end before a
    // final capacity/blob wait. Only the measured control frame remains.
    drop(initial);
    let mut budget = WaitBudget {
        spent: Duration::ZERO,
        limit: resources.timeout(),
    };
    let mut opened = None::<locations::Location>;
    let (mut capacity_reported, mut blob_reported) = (false, false);
    loop {
        check()?;
        let validate = || {
            check()?;
            project.validate()?;
            payload_location.validate()?;
            container_location.validate()?;
            if let Some(shared) = &shared {
                shared.validate()?;
            }
            if let Some(opened) = &opened {
                opened.validate()?;
            }
            Ok(())
        };
        validate()?;
        let request = plan.request(&paths.root, shared.as_ref())?;
        let capacity_attempt = Instant::now();
        let work = match resources.try_reserve("publication", request)? {
            Admission::Granted(work) => work,
            Admission::Wait(_) => {
                if !capacity_reported {
                    db.append_event(contract.stage(),contract.run(generation.head()),contract.wait_message(),
                        json!({"model":contract.publication_model(),"resource":"capacity","control":build.snapshot()}))?;
                    capacity_reported = true;
                }
                budget.wait(capacity_attempt, &validate)?;
                continue;
            }
        };
        let work = Arc::new(work);
        let bounded = db.with_inspection_limits(plan.metadata.limits)?;
        if work.snapshot().owner.attempt_id != generation.head().attempt_id
            || work.snapshot().owner.project_root != project.path()
            || !(work.snapshot().owner.stage == generation.head().stage
                || work
                    .snapshot()
                    .owner
                    .stage
                    .starts_with(&format!("{}.", generation.head().stage)))
        {
            bail!("payload publication execution allowance belongs to another attempt/project");
        }
        validate_policy(&bounded, &work)?;
        let current = Plan::capture(
            &bounded,
            generation,
            paths,
            outputs,
            shared.is_some(),
            &validate,
        )?;
        if !plan.same_payload(&current) {
            bail!("payload publication payload or destination settings changed during admission");
        }
        if current.metadata.memory_bytes > plan.metadata.memory_bytes
            || current.source_metadata.map_or(0, |p| p.memory_bytes)
                > plan.source_metadata.map_or(0, |p| p.memory_bytes)
            || current.local_bytes > plan.local_bytes
        {
            plan = current;
            drop(bounded);
            drop(work);
            budget.wait(Instant::now(), &validate)?;
            continue;
        }
        let mut records = outputs
            .iter()
            .map(|(kind, path)| {
                let artifact = ManifestArtifact::snapshot_checked(kind.as_str(), path, &validate)?;
                Ok(ArtifactRecord {
                    project_id: db.project_id().into(),
                    run_accession: contract.run(generation.head()).map(str::to_owned),
                    kind: *kind,
                    path: artifact.path,
                    blob_id: None,
                    shared_path: None,
                    checksum_type: artifact.checksum_type,
                    checksum: artifact.checksum,
                    bytes: artifact.bytes,
                    created_at: now_rfc3339(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut ready_destination = None;
        let prepared = if let Some(shared) = shared.as_ref().filter(|_| plan.views.is_some()) {
            let store = SharedStore::open(shared.path())?;
            validate()?;
            let destination = locations::Location::capture(store.root())?;
            if let Some(old) = &opened {
                old.validate()?;
            }
            let io_check = || {
                validate()?;
                destination.validate()
            };
            let blob_attempt = std::cell::Cell::new(None);
            let before_lock = || {
                budget.remaining()?;
                blob_attempt.set(Some(Instant::now()));
                Ok(())
            };
            let Some(prepared) = plan
                .views
                .as_ref()
                .context("payload view plan missing")?
                .prepare(
                    &bounded,
                    &store,
                    &work,
                    &mut records,
                    &io_check,
                    &before_lock,
                )?
            else {
                drop(records);
                drop(bounded);
                drop(work);
                drop(store);
                opened = Some(destination);
                if !blob_reported {
                    db.append_event(contract.stage(),contract.run(generation.head()),contract.wait_message(),
                        json!({"model":contract.publication_model(),"resource":"blob","control":build.snapshot()}))?;
                    blob_reported = true;
                }
                budget.wait(
                    blob_attempt
                        .get()
                        .context("payload blob exclusion attempt missing")?,
                    check,
                )?;
                continue;
            };
            ready_destination = Some(destination);
            Some(prepared)
        } else {
            None
        };
        validate()?;
        let mut locations = vec![project, container_location, payload_location];
        locations.extend(shared);
        locations.extend(ready_destination);
        for location in &locations {
            location.validate()?;
        }
        let bounded = generation.admit_publication(work.clone(), plan.metadata.limits)?;
        bounded.append_event(contract.stage(),contract.run(generation.head()),contract.admitted_message(),
            json!({"model":contract.publication_model(),"publication":work.snapshot(),"control":build.snapshot()}))?;
        return Ok(Prepared {
            db: bounded,
            records,
            views: prepared,
            _work: work,
            _control: build,
            locations,
            head: generation.head().clone(),
        });
    }
}
