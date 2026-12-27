//! Seed an owned download for extraction tests and the calibration example.
use anyhow::{Context, Result};
use rnaa_ingest::{
    download::source_request_digest,
    extract::{ExtractOptions, ReadDemand, extract_owned},
};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths,
    RunRecord, RunState,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage},
    resources::ResourceConfig,
};
use std::{fs, path::Path};

pub fn resources(root: &Path, wait_seconds: u64) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 3,
        memory_mb: 2048,
        disk_headroom_mb: 0,
        wait_seconds,
    }
}

pub fn create_project(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &mut RunRecord,
) -> Result<Database> {
    let db = Database::create(&paths.root, config)?;
    config.save(&paths.config_path)?;
    run.project_id = db.project_id().into();
    db.upsert_run(run)?;
    Ok(db)
}

pub fn extraction_lease(db: &Database, accession: &str) -> Result<JobLease> {
    JobLease::try_acquire(
        db,
        JobStage::Extract,
        Some(accession),
        &[
            RunState::ExtractPending,
            RunState::Verified,
            RunState::ExtractFailed,
        ],
    )?
    .context("extraction owner is live, unexpired, or not ready; retry after recovery")
}

pub fn extract(
    lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &ExtractOptions,
) -> Result<GenerationHead> {
    extract_owned(
        lease,
        paths,
        config,
        run,
        archive,
        options,
        ReadDemand::Physical,
    )?
    .context("missing extracted generation")
}

pub fn download_lease(db: &Database, run: &RunRecord) -> Result<JobLease> {
    JobLease::try_acquire(
        db,
        JobStage::Download,
        Some(&run.run_accession),
        &[RunState::Verified],
    )?
    .context("download seed lease")
}

pub fn seed_archive(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    inputs: &[ManifestArtifact],
    write: impl FnOnce(&Path, &Fence<'_>) -> Result<()>,
) -> Result<ManifestArtifact> {
    let subject = &run.run_accession;
    let db = lease.database();
    let fence = db.job_fence();
    let digest = source_request_digest(run, config.download.prefer)?;
    db.set_job_request(&digest)?;
    let mut generation = Generation::begin(&db, OutputGroup::Download)?;
    let path = generation
        .paths(paths)?
        .raw_run_dir(subject)
        .join(&run.remote_files[0].basename);
    fs::create_dir_all(path.parent().context("archive parent missing")?)?;
    write(&path, &fence)?;
    let archive = ManifestArtifact::snapshot_checked("SRA", &path, &fence)?;
    generation.seal_with_inputs(std::slice::from_ref(&path), &digest, inputs)?;
    generation.commit(
        &[ArtifactRecord::local(
            db.project_id(),
            Some(subject),
            ArtifactKind::Sra,
            archive.clone(),
        )],
        |db| db.set_run_state(subject, RunState::ExtractPending, None),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(archive)
}
