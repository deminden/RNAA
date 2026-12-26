//! End producer work before separately admitted final payload publication.
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectPaths,
    error::Condition,
    generations::{Generation, GenerationHead, GenerationMetadataPlan, OutputGroup},
    jobs::lifecycle,
};
use rnaa_storage::{
    resources::{Admission, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::{PreparedViews, SharedStore},
};
use serde::Serialize;
use serde_json::json;
use std::{
    fs,
    path::{Path, PathBuf},
    sync::Arc,
    time::{Duration, Instant},
};
mod contract;
use contract::Contract;
mod locations;
mod views;
use locations::PublicationAuthority;

mod planning;
use planning::Plan;
#[cfg(all(test, unix))]
mod tests;

pub struct Prepared {
    pub db: Database,
    records: Vec<ArtifactRecord>,
    views: Option<PreparedViews>,
    _work: Arc<ResourceReservation>,
    _control: ResourceReservation,
    locations: Vec<locations::Location>,
    head: GenerationHead,
}
impl Prepared {
    /// Sealing authenticates the expected local digests under the retained allowance.
    pub fn commit<P: Serialize, W>(
        &self,
        publication: lifecycle::Publication<'_, P>,
        fence: &Fence<'_>,
        before_commit: impl FnOnce(&GenerationHead) -> Result<W>,
        complete: impl FnOnce(&Database, &W) -> Result<()>,
    ) -> Result<W> {
        self.validate()?;
        let witness = publication.verify_after_currency().commit(
            &self.records,
            fence,
            before_commit,
            |db, witness| {
                self.validate_registration(db)?;
                complete(db, witness)
            },
        )?;
        self.finish()?;
        Ok(witness)
    }

    pub fn records(&self) -> &[ArtifactRecord] {
        &self.records
    }

    pub fn validate(&self) -> Result<()> {
        for location in &self.locations {
            location.validate()?;
        }
        Ok(())
    }
    pub fn allowance(&self) -> Arc<ResourceReservation> {
        self._work.clone()
    }
    fn validate_registration(&self, db: &Database) -> Result<()> {
        self.validate()?;
        if db.path() != self.db.path() || db.project_id() != self.db.project_id() {
            bail!("payload registration belongs to another project");
        }
        db.check_job_attempt(&self.head.attempt_id)
    }
    fn finish(&self) -> Result<()> {
        self.validate()?;
        if let Some(views) = &self.views {
            views.finish()?;
        }
        self.validate()
    }
}

pub fn control_bytes(
    documents: &impl Serialize,
    fixed_bytes: u64,
    fence: &Fence<'_>,
) -> Result<u64> {
    rnaa_storage::util::json_size_checked(documents, fence)?
        .checked_mul(32)
        .and_then(|bytes| bytes.checked_add(fixed_bytes))
        .context("payload publication control estimate overflow")
}
struct WaitBudget {
    spent: Duration,
    limit: Duration,
}

impl WaitBudget {
    fn remaining(&self) -> Result<Duration> {
        if self.spent >= self.limit {
            return Err(Condition::ResourceRefused
                .with_message("payload publication capacity/blob wait budget exhausted; retry"));
        }
        Ok(self.limit - self.spent)
    }
    fn wait(&mut self, attempt: Instant, authority: &PublicationAuthority<'_>) -> Result<()> {
        authority.poll()?;
        self.spent += attempt.elapsed();
        let remaining = self.remaining()?;
        let started = Instant::now();
        std::thread::sleep(Duration::from_millis(25).min(remaining));
        authority.poll()?;
        self.spent += started.elapsed();
        self.remaining().map(|_| ())
    }
}

/// The outputs to publish and the claims their publication runs under.
pub struct Payload<'a> {
    /// All outputs with their producer's role, path and digest.
    pub outputs: &'a [ManifestArtifact],
    pub resources: &'a ExecutionResources,
    /// Producer claims: the first covers inspection and the control frame.
    pub claims: Vec<ResourceReservation>,
    pub control_bytes: u64,
    /// Working bytes requested by an independently admitted input source.
    pub source_verification_bytes: u64,
}

struct Publication<'a> {
    db: &'a Database,
    paths: &'a ProjectPaths,
    contract: Contract,
    outputs: &'a [ManifestArtifact],
    resources: &'a ExecutionResources,
    source_verification_bytes: u64,
    control: ResourceReservation,
    project: locations::Location,
    container: locations::Location,
    payload: locations::Location,
    shared: Option<locations::Location>,
    plan: Plan,
}

enum Attempt {
    CapacityWait(Instant),
    Replan(Plan),
    BlobWait {
        destination: locations::Location,
        started: Instant,
    },
    Ready {
        work: Arc<ResourceReservation>,
        records: Vec<ArtifactRecord>,
        views: Option<PreparedViews>,
        destination: Option<locations::Location>,
    },
}

impl<'a> Publication<'a> {
    fn inspect(
        db: &'a Database,
        generation: &Generation,
        paths: &'a ProjectPaths,
        shared_root: &str,
        payload: Payload<'a>,
        authority: &PublicationAuthority<'_>,
    ) -> Result<Self> {
        let Payload {
            outputs,
            resources,
            claims,
            control_bytes,
            source_verification_bytes,
        } = payload;
        let head = generation.head();
        let contract = Contract::new(head.output_group)?;
        let project_root = fs::canonicalize(&paths.root)?;
        if fs::canonicalize(
            db.path()
                .parent()
                .context("payload project database has no root")?,
        )? != project_root
            || head.payload_path
                != project_root
                    .join(".rnaa_generations")
                    .join(&head.generation_id)
                    .join("payload")
        {
            bail!("payload generation, paths and database belong to different projects");
        }
        contract.validate_outputs(outputs)?;
        if outputs.iter().any(|file| {
            let path = Path::new(&file.path);
            !path.starts_with(&head.payload_path)
                || path
                    .components()
                    .any(|c| matches!(c, std::path::Component::ParentDir))
        }) {
            bail!("payload publication cannot name external paths");
        }
        let mut claims = claims.into_iter();
        let mut control = claims
            .next()
            .context("payload initial inspection allowance missing")?;
        db.check_job_attempt(&head.attempt_id)?;
        db.check_job_scope(head.stage.parse()?, head.run_accession())?;
        let all_claims = || claims.as_slice().iter().chain(std::iter::once(&control));
        let minimum_memory = if head.output_group == OutputGroup::Download {
            GenerationMetadataPlan::DOWNLOAD_PROCESS_MEMORY_BYTES
        } else {
            GenerationMetadataPlan::PROCESS_MEMORY_BYTES
        };
        if control.snapshot().requested.memory_bytes < minimum_memory
            || !all_claims().any(|r| r.snapshot().requested.cpu_threads > 0)
            || all_claims().any(|r| {
                !head.owns_reservation(&r.snapshot().owner, &project_root)
                    || r.pool_root() != resources.pool().root()
            })
        {
            bail!("payload final inspection requires its build allowance");
        }

        let project = locations::Location::capture(&paths.root)?;
        if control.snapshot().owner.project_root != project.path() {
            bail!("payload publication build allowance belongs to another project");
        }
        let container = locations::Location::capture(
            head.payload_path
                .parent()
                .context("payload generation container missing")?,
        )?;
        let payload = locations::Location::capture(&head.payload_path)?;
        let shared = SharedStore::configured_root(shared_root, &paths.root)
            .map(|path| locations::Location::capture(&path))
            .transpose()?;
        let plan = Plan::capture(
            db,
            generation,
            paths,
            &generation.stored(outputs),
            shared.is_some(),
            authority,
        )?;
        let control_bytes = rnaa_storage::util::json_size_checked(&plan.views, authority.fence)?
            .checked_mul(64)
            .and_then(|n| n.checked_add(control_bytes))
            .and_then(|n| n.checked_add(128 * 1024))
            .context("payload publication control overflow")?;
        let thin = ResourceRequest::on_disk(0, control_bytes, paths.root.clone(), 256 * 1024);
        if thin.memory_bytes > control.snapshot().requested.memory_bytes {
            return Err(Condition::ResourceRefused
                .with_message("payload retained control exceeds its build allowance"));
        }
        // Keep the full memory allowance until the producer CPU is returned.
        drop(claims);
        if control.try_resize(thin)?.is_some() {
            return Err(Condition::ResourceRefused
                .with_message("payload build allowance could not shrink to its control frame"));
        }
        Ok(Self {
            db,
            paths,
            contract,
            outputs,
            resources,
            source_verification_bytes,
            control,
            project,
            container,
            payload,
            shared,
            plan,
        })
    }

    fn records(
        &self,
        head: &GenerationHead,
        authority: &PublicationAuthority<'_>,
    ) -> Result<Vec<ArtifactRecord>> {
        self.outputs
            .iter()
            .map(|file| {
                // Local digests are authenticated during sealing. Shared view
                // preparation verifies every file it will replace.
                if self
                    .plan
                    .views
                    .as_ref()
                    .is_some_and(|views| !views.contains(Path::new(&file.path)))
                    && !authority.with_read_fence(|fence| file.matches_file_checked(fence))?
                {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "payload changed before publication: {}",
                        file.path
                    )));
                }
                Ok(ArtifactRecord::local(
                    self.db.project_id(),
                    head.run_accession(),
                    file.kind.parse()?,
                    file.clone(),
                ))
            })
            .collect()
    }

    fn attempt(
        &self,
        generation: &Generation,
        opened: Option<&locations::Location>,
        authority: &PublicationAuthority<'_>,
        budget: &WaitBudget,
        validate_policy: &impl Fn(&Database, &Arc<ResourceReservation>) -> Result<()>,
    ) -> Result<Attempt> {
        authority.poll()?;
        let shared = self
            .shared
            .as_ref()
            .zip(self.plan.views.as_ref())
            .map(|(root, views)| (root.path(), views.budget));
        let request = self.plan.metadata.publication_request(
            &self.paths.root,
            shared,
            self.source_verification_bytes,
        )?;
        let started = Instant::now();
        let Admission::Granted(work) = self.resources.try_reserve("publication", request)? else {
            return Ok(Attempt::CapacityWait(started));
        };
        let work = Arc::new(work);
        let bounded = self.db.with_inspection_limits(self.plan.metadata.limits)?;
        if !generation
            .head()
            .owns_reservation(&work.snapshot().owner, self.project.path())
        {
            bail!("payload publication execution allowance belongs to another attempt/project");
        }
        validate_policy(&bounded, &work)?;
        let current = Plan::capture(
            &bounded,
            generation,
            self.paths,
            &generation.stored(self.outputs),
            self.shared.is_some(),
            authority,
        )?;
        if !self.plan.same_payload(&current) {
            return Err(Condition::InputChanged.with_message(
                "payload publication files or destination settings changed during admission",
            ));
        }
        if !self.plan.covers(&current) {
            return Ok(Attempt::Replan(current));
        }

        let mut records = self.records(generation.head(), authority)?;
        let (views, destination) =
            if let Some((shared, plan)) = self.shared.as_ref().zip(self.plan.views.as_ref()) {
                plan.validate_files(authority)?;
                authority.fence.check_now()?;
                authority.validate_locations()?;
                let store = SharedStore::open(shared.path())?;
                authority.poll()?;
                let destination = locations::Location::capture(store.root())?;
                if let Some(old) = opened {
                    old.validate()?;
                }
                let mut io_locations = authority.locations.to_vec();
                io_locations.push(&destination);
                let io_authority = PublicationAuthority {
                    fence: authority.fence,
                    locations: &io_locations,
                };
                let blob_attempt = std::cell::Cell::new(None);
                let before_lock = || {
                    budget.remaining()?;
                    blob_attempt.set(Some(Instant::now()));
                    Ok(())
                };
                let Some(views) = plan.prepare(
                    &bounded,
                    &store,
                    &work,
                    &mut records,
                    &io_authority,
                    &before_lock,
                )?
                else {
                    return Ok(Attempt::BlobWait {
                        destination,
                        started: blob_attempt
                            .get()
                            .context("payload blob exclusion attempt missing")?,
                    });
                };
                (Some(views), Some(destination))
            } else {
                (None, None)
            };
        authority.poll()?;
        Ok(Attempt::Ready {
            work,
            records,
            views,
            destination,
        })
    }

    fn report_wait(
        &self,
        head: &GenerationHead,
        resource: &str,
        budget: &WaitBudget,
        reported: &mut bool,
    ) -> Result<()> {
        if !*reported {
            let events = self.contract.events();
            self.db.append_event(
                self.contract.stage(),
                head.run_accession(),
                events.wait,
                json!({
                    "model": events.publication_model,
                    "resource": resource,
                    "wait_spent_seconds": budget.spent.as_secs_f64(),
                    "control": self.control.snapshot(),
                }),
            )?;
            *reported = true;
        }
        Ok(())
    }

    fn finish(
        self,
        generation: &mut Generation,
        work: Arc<ResourceReservation>,
        records: Vec<ArtifactRecord>,
        views: Option<PreparedViews>,
        destination: Option<locations::Location>,
    ) -> Result<Prepared> {
        let mut locations = vec![self.project, self.container, self.payload];
        locations.extend(self.shared);
        locations.extend(destination);
        for location in &locations {
            location.validate()?;
        }
        let bounded = generation.admit_publication(work.clone(), self.plan.metadata.limits)?;
        let events = self.contract.events();
        bounded.append_event(
            self.contract.stage(),
            generation.head().run_accession(),
            events.admitted,
            json!({
                "model": events.publication_model,
                "publication": work.snapshot(),
                "control": self.control.snapshot(),
            }),
        )?;
        Ok(Prepared {
            db: bounded,
            records,
            views,
            _work: work,
            _control: self.control,
            locations,
            head: generation.head().clone(),
        })
    }
}

/// The first initial claim covers bounded inspection and the retained control
/// frame; extra claims may supply its CPU. All producer claims end before final
/// capacity/blob waits. The policy callback uses the provided full allowance;
/// acquiring another CPU allowance inside it would deadlock a one-CPU consumer.
pub fn prepare(
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    shared_root: &str,
    payload: Payload<'_>,
    fence: &Fence<'_>,
    validate_policy: &impl Fn(&Database, &Arc<ResourceReservation>) -> Result<()>,
) -> Result<Prepared> {
    let initial_authority = PublicationAuthority {
        fence,
        locations: &[],
    };
    let mut publication = Publication::inspect(
        db,
        generation,
        paths,
        shared_root,
        payload,
        &initial_authority,
    )?;
    let mut budget = WaitBudget {
        spent: Duration::ZERO,
        limit: publication.resources.timeout(),
    };
    let mut opened = None;
    let (mut capacity_reported, mut blob_reported) = (false, false);
    loop {
        let mut locations = vec![
            &publication.project,
            &publication.payload,
            &publication.container,
        ];
        locations.extend(&publication.shared);
        locations.extend(&opened);
        let authority = PublicationAuthority {
            fence,
            locations: &locations,
        };
        // Each attempt releases its work and store claims before the next wait.
        match publication.attempt(
            generation,
            opened.as_ref(),
            &authority,
            &budget,
            validate_policy,
        )? {
            Attempt::CapacityWait(started) => {
                publication.report_wait(
                    generation.head(),
                    "capacity",
                    &budget,
                    &mut capacity_reported,
                )?;
                budget.wait(started, &authority)?;
            }
            Attempt::Replan(plan) => {
                publication.plan = plan;
                budget.wait(Instant::now(), &authority)?;
            }
            Attempt::BlobWait {
                destination,
                started,
            } => {
                opened = Some(destination);
                publication.report_wait(generation.head(), "blob", &budget, &mut blob_reported)?;
                budget.wait(started, &initial_authority)?;
            }
            Attempt::Ready {
                work,
                records,
                views,
                destination,
            } => {
                return publication.finish(generation, work, records, views, destination);
            }
        }
    }
}
