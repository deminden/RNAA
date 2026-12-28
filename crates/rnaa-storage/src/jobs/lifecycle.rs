//! Shared phase ordering under a project or scheduler-owned job.
use crate::error::Condition;
use crate::{
    ArtifactRecord, Database, Fence, ManifestArtifact, ProjectPaths, ProjectStageState, RunState,
    fingerprint::StageRequest,
    generations::{Generation, GenerationHead},
    jobs::{JobLease, JobOutcome, JobStage},
};
use anyhow::Result;
use serde::Serialize;
use serde_json::json;
use std::{
    path::PathBuf,
    time::{Duration, Instant},
};

const POLL: Duration = Duration::from_millis(500);

pub struct OwnedStage<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub attempt: &'a str,
    pub fence: &'a Fence<'a>,
}

pub enum Step<Ready, Output> {
    Ready(Ready),
    Complete(Output),
}

pub trait Stage: Sized {
    type Ready;
    type Computed;
    type Output;

    /// Recover inputs, build the request and check reusable results.
    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<Self::Ready, Self::Output>>;

    /// Admit computation and finish all work that needs the execution reservation.
    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut Self::Ready,
    ) -> Result<Step<Self::Computed, Self::Output>>;

    /// Admit publication and check currency both before and during the catalog commit.
    fn publish(
        owned: &OwnedStage<'_>,
        ready: Self::Ready,
        computed: Self::Computed,
    ) -> Result<Self::Output>;
}

/// Run a stage with the caller's owned catalog and cancellation fence.
pub fn run_owned<S: Stage>(owned: &OwnedStage<'_>, stage: S) -> Result<S::Output> {
    let mut ready = match stage.prepare(owned)? {
        Step::Complete(output) => return Ok(output),
        Step::Ready(ready) => ready,
    };
    match S::execute(owned, &mut ready)? {
        Step::Complete(output) => Ok(output),
        Step::Ready(computed) => S::publish(owned, ready, computed),
    }
}

/// Run a stage whose lease is already held by the scheduler.
pub fn run_leased<S: Stage>(paths: &ProjectPaths, lease: &JobLease, stage: S) -> Result<S::Output> {
    let db = lease.database();
    let fence = db.job_fence();
    run_owned(
        &OwnedStage {
            paths,
            db: &db,
            attempt: lease.attempt_id(),
            fence: &fence,
        },
        stage,
    )
}

/// Take the project's analysis lease, waiting for another command that has it.
pub fn wait_for_project(db: &Database, job: JobStage) -> Result<JobLease> {
    let limit = Duration::from_secs(db.catalog_config()?.resources.wait_seconds);
    let started = Instant::now();
    loop {
        if let Some(lease) = JobLease::try_acquire(db, job, None, &[])? {
            return Ok(lease);
        }
        let waited = started.elapsed();
        if waited >= limit {
            return Err(Condition::ResourceRefused.with_message(format_args!(
                "another analysis of this project is still running after {} s (resources.wait_seconds); inspect `rnaa jobs list`",
                limit.as_secs()
            )));
        }
        if waited < POLL {
            eprintln!("{job} waits for another analysis of this project to end");
        }
        std::thread::sleep(POLL.min(limit - waited));
    }
}

pub fn run_project<S: Stage>(
    paths: &ProjectPaths,
    db: &Database,
    job: JobStage,
    stage: S,
) -> Result<S::Output> {
    let mut lease = wait_for_project(db, job)?;
    let result = lease.database().with_job_check_session().and_then(|db| {
        let paths = paths.with_generation_heads(&db)?;
        let fence = db.job_fence();
        let owned = OwnedStage {
            paths: &paths,
            db: &db,
            attempt: lease.attempt_id(),
            fence: &fence,
        };
        run_owned(&owned, stage)
    });
    if let Err(error) = &result {
        let _ = lease.database().set_project_stage_state(
            job.as_str(),
            ProjectStageState::Failed,
            Some(&format!("{error:#}")),
        );
    }
    lease.finish_result(result, |_| JobOutcome::Succeeded)
}

/// Record a failed ingest attempt through its owned catalog transaction.
pub fn fail_run(db: &Database, run: &str, stage: JobStage, error: &anyhow::Error) -> Result<()> {
    let (state, event) = match stage {
        JobStage::Download => (RunState::DownloadFailed, "download failed"),
        JobStage::Preprocess => (RunState::PreprocessFailed, "preprocessing failed"),
        JobStage::Quant => (RunState::QuantFailed, "quantification failed"),
        _ => anyhow::bail!("{stage} has no ingest failure transition"),
    };
    let message = format!("{error:#}");
    db.atomic(|db| {
        db.set_run_state(run, state, Some(&message))?;
        db.append_event(
            stage.as_str(),
            Some(run),
            event,
            json!({
                "error": message,
                "error_condition": crate::error::condition(error),
                "failure": crate::error::Failure::of(error),
            }),
        )?;
        // Quantification returns the generation before its caller closes the lease.
        if stage != JobStage::Quant {
            db.complete_owned_job(JobOutcome::Failed, Some(&message))?;
        }
        Ok(())
    })
}

/// The generation, scientific request and outcome for a catalog commit.
pub struct Publication<'a, P> {
    generation: &'a mut Generation,
    request: &'a StageRequest<P>,
    inputs: &'a [ManifestArtifact],
    archives: &'a [crate::manifest::ArchiveReference<'a>],
    defer_digests: bool,
    /// Override the nonempty output requirement for diagnostic payloads.
    pub required: Option<&'a [PathBuf]>,
    pub outcome: JobOutcome,
    pub message: Option<&'a str>,
}

impl<'a, P: Serialize> Publication<'a, P> {
    pub fn new(
        generation: &'a mut Generation,
        request: &'a StageRequest<P>,
        inputs: &'a [ManifestArtifact],
    ) -> Self {
        Self {
            generation,
            request,
            inputs,
            archives: &[],
            defer_digests: false,
            required: None,
            outcome: JobOutcome::Succeeded,
            message: None,
        }
    }

    /// With witnesses for every payload file, authenticate inputs and payload
    /// after the currency callback and before writing the seal.
    pub fn verify_after_currency(mut self) -> Self {
        self.defer_digests = true;
        self
    }

    pub fn with_archive_references(
        mut self,
        archives: &'a [crate::manifest::ArchiveReference<'a>],
    ) -> Self {
        self.archives = archives;
        self
    }

    /// Check currency and register the sealed payload and outcome in one transaction.
    pub fn commit<W>(
        self,
        records: &[ArtifactRecord],
        fence: &Fence<'_>,
        before_commit: impl FnOnce(&GenerationHead) -> Result<W>,
        complete: impl FnOnce(&Database, &W) -> Result<()>,
    ) -> Result<W> {
        fence.check_now()?;
        let seal = self.generation.prepare_request_seal(
            self.request,
            self.inputs,
            records,
            self.required,
            self.defer_digests,
            fence,
        )?;
        let pending = if self.defer_digests {
            Some(seal)
        } else {
            self.generation.install_seal(seal, fence)?;
            None
        };
        let witness = before_commit(self.generation.head())?;
        self.generation.commit_publication(
            records,
            |db| complete(db, &witness),
            self.outcome,
            self.message,
            fence,
            crate::generations::CommitEvidence {
                pending_seal: pending,
                archives: self.archives,
            },
        )?;
        Ok(witness)
    }
}
