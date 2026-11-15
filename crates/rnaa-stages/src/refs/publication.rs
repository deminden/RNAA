//! Release native build capacity before a separately admitted final publication.
use super::*;
use rnaa_core::{
    generations::{GenerationMetadataPlan, PublicationPayloadPlan},
    resources::{Admission, DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::SharedStore,
};
use std::{
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
mod locations;
#[cfg(test)]
mod tests;
mod views;

#[derive(Debug, PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    views: Option<views::Views>,
    local_bytes: u64,
    placement: Placement,
}
#[derive(Debug, PartialEq, Eq)]
struct Placement {
    catalog: Option<PathBuf>,
    disk: Option<Option<PathBuf>>,
}
impl Placement {
    fn capture(db: &Database, paths: &ProjectPaths) -> Result<Self> {
        let config: ProjectConfig = serde_json::from_str(&db.project()?.config_json)?;
        let catalog = SharedStore::configured_root(&config.storage.shared_root, &paths.root);
        let disk = match paths.config_path.symlink_metadata() {
            Ok(m) => {
                if !m.is_file() || m.file_type().is_symlink() {
                    bail!("reference configuration must be a regular file");
                }
                let config = ProjectConfig::load(&paths.config_path)?;
                Some(SharedStore::configured_root(
                    &config.storage.shared_root,
                    &paths.root,
                ))
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
            Err(e) => return Err(e.into()),
        };
        Ok(Self { catalog, disk })
    }
}
impl Plan {
    fn capture(
        db: &Database,
        generation: &Generation,
        paths: &ProjectPaths,
        outputs: &[(ArtifactKind, PathBuf)],
        shared: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        check()?;
        let payload = generation.publication_payload_plan()?;
        if payload.files != 6 {
            bail!("reference publication contains unexpected or missing files");
        }
        let additional = payload
            .encoded_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(1024 * 1024))
            .context("reference publication metadata overflow")?;
        let metadata = db
            .publication_metadata_plan()?
            .with_additional_metadata(additional)?;
        let metadata = match paths.config_path.symlink_metadata() {
            Ok(m) if m.is_file() && !m.file_type().is_symlink() => {
                metadata.with_config_file(&paths.config_path)?
            }
            Ok(_) => bail!("reference configuration must be a regular file"),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => metadata,
            Err(e) => return Err(e.into()),
        };
        let views = shared
            .then(|| views::Views::capture(outputs, check))
            .transpose()?;
        let local_bytes = metadata
            .limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .and_then(|n| n.checked_add(views.as_ref().map_or(0, |v| v.local_bytes)))
            .context("reference publication disk overflow")?;
        Ok(Self {
            metadata,
            payload,
            views,
            local_bytes,
            placement: Placement::capture(db, paths)?,
        })
    }
    fn same_payload(&self, other: &Self) -> bool {
        self.payload == other.payload
            && self.views == other.views
            && self.placement == other.placement
    }
    fn request(
        &self,
        project: &Path,
        shared: Option<&locations::Location>,
    ) -> Result<ResourceRequest> {
        let mut disks = vec![DiskRequest {
            path: project.into(),
            bytes: self.local_bytes,
        }];
        if let (Some(root), Some(views)) = (shared, &self.views) {
            disks.push(DiskRequest {
                path: root.path().into(),
                bytes: views.shared_bytes,
            });
        }
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: self
                .metadata
                .memory_bytes
                .checked_add(self.views.as_ref().map_or(0, |v| v.memory_bytes))
                .context("reference publication memory overflow")?,
            disks,
        })
    }
}
pub(super) struct Prepared {
    pub db: Database,
    pub records: Vec<ArtifactRecord>,
    views: Option<views::PreparedViews>,
    _work: Arc<ResourceReservation>,
    _control: ResourceReservation,
    locations: Vec<locations::Location>,
}
impl Prepared {
    pub fn validate(&self) -> Result<()> {
        for location in &self.locations {
            location.validate()?;
        }
        Ok(())
    }
    pub fn register(&self, db: &Database) -> Result<()> {
        self.validate()?;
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
            bail!("reference publication capacity/blob wait budget exhausted; retry");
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

#[allow(clippy::too_many_arguments)]
pub(super) fn prepare(
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    outputs: &[(ArtifactKind, PathBuf)],
    resources: &ExecutionResources,
    mut build: ResourceReservation,
    control_bytes: u64,
    check: &impl Fn() -> Result<()>,
    validate_policy: &impl Fn(&Database) -> Result<()>,
) -> Result<Prepared> {
    if build.snapshot().requested.memory_bytes < 64 * 1024 * 1024
        || build.snapshot().requested.cpu_threads < 1
        || build.snapshot().owner.attempt_id != generation.head().attempt_id
    {
        bail!("reference final inspection requires its build allowance");
    }
    let project = locations::Location::capture(&paths.root)?;
    if build.snapshot().owner.project_root != project.path() {
        bail!("reference publication build allowance belongs to another project");
    }
    let container_location = locations::Location::capture(
        generation
            .head()
            .payload_path
            .parent()
            .context("reference generation container missing")?,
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
        .context("reference publication control overflow")?;
    let thin = ResourceRequest {
        cpu_threads: 0,
        memory_bytes: control_bytes,
        disks: vec![DiskRequest {
            path: paths.root.clone(),
            bytes: 256 * 1024,
        }],
    };
    if thin.memory_bytes > build.snapshot().requested.memory_bytes {
        bail!("reference retained control exceeds its build allowance");
    }
    if build.try_resize(thin)?.is_some() {
        bail!("reference build allowance could not shrink to its control frame");
    }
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
                    db.append_event("refs",None,"reference publication waiting",
                        json!({"model":"reference-publication-v1","resource":"capacity","control":build.snapshot()}))?;
                    capacity_reported = true;
                }
                budget.wait(capacity_attempt, &validate)?;
                continue;
            }
        };
        let bounded = db.with_inspection_limits(plan.metadata.limits)?;
        if work.snapshot().owner.attempt_id != generation.head().attempt_id
            || work.snapshot().owner.project_root != project.path()
        {
            bail!("reference publication execution allowance belongs to another attempt/project");
        }
        validate_policy(&bounded)?;
        let current = Plan::capture(
            &bounded,
            generation,
            paths,
            outputs,
            shared.is_some(),
            &validate,
        )?;
        if !plan.same_payload(&current) {
            bail!("reference publication payload or destination settings changed during admission");
        }
        if current.metadata.memory_bytes > plan.metadata.memory_bytes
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
                    run_accession: None,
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
        let prepared = if let Some(shared) = &shared {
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
                .context("reference view plan missing")?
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
                    db.append_event("refs",None,"reference publication waiting",
                        json!({"model":"reference-publication-v1","resource":"blob","control":build.snapshot()}))?;
                    blob_reported = true;
                }
                budget.wait(
                    blob_attempt
                        .get()
                        .context("reference blob exclusion attempt missing")?,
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
        let work = Arc::new(work);
        let bounded = generation.admit_publication(work.clone(), plan.metadata.limits)?;
        bounded.append_event("refs",None,"reference publication resources admitted",
            json!({"model":"reference-publication-v1","publication":work.snapshot(),"control":build.snapshot()}))?;
        return Ok(Prepared {
            db: bounded,
            records,
            views: prepared,
            _work: work,
            _control: build,
            locations,
        });
    }
}
