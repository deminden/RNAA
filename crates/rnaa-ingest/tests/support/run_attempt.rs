//! Owned ingest attempts for native engine tests.
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RunRecord, RunState,
    generations::{Generation, OutputGroup},
    jobs::JobLease,
    resources::{ExecutionResources, ReservationOwner},
};
use std::{fs, path::Path};

pub struct RunAttempt {
    pub generation: Generation,
    pub paths: ProjectPaths,
    pub run: RunRecord,
    pub resources: ExecutionResources,
    pub lease: JobLease,
}

impl RunAttempt {
    pub fn start(
        root: &Path,
        mut run: RunRecord,
        config: &ProjectConfig,
        group: OutputGroup,
    ) -> Result<Self> {
        fs::create_dir_all(root)?;
        let root = root.canonicalize()?;
        let db = Database::create(&root, config)?;
        run.project_id = db.project_id().into();
        db.upsert_run(&run)?;
        let accession = &run.run_accession;
        let stage = group.as_str();
        let lease =
            JobLease::try_acquire(&db, stage.parse()?, Some(accession), &[RunState::Verified])?
                .with_context(|| format!("fixture {stage} attempt was not acquired"))?;
        let generation = Generation::begin(&lease.database(), group)?;
        let paths = generation.paths(&ProjectPaths::new(root.clone()))?;
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner::new(root, stage, lease.attempt_id(), Some(accession)),
        )?;
        Ok(Self {
            generation,
            paths,
            run,
            resources,
            lease,
        })
    }
}
