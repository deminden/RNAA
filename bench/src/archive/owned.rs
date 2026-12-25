//! Qualification seed, not a replacement for RNAA's download/scheduler workflow.
use super::*;
use rnaa_ingest::extract::{ExtractionSource, selected_archive};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RemoteFile, RemoteFileKind,
    config::DownloadPreference,
    fingerprint::StageRequest,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome, lifecycle::Publication},
};
use std::num::NonZeroUsize;

pub(super) fn qualify(
    paths: &ProjectPaths,
    mut run: RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
    history: Option<NonZeroUsize>,
) -> Result<()> {
    let fresh = !paths.db_path.exists();
    if !fresh && history.is_some() {
        bail!("extraction history calibration requires a fresh project");
    }
    let mut config = if fresh {
        ProjectConfig::default()
    } else {
        ProjectConfig::load(&paths.config_path)?
    };
    config.download.prefer = DownloadPreference::Sra;
    config.resources = archive_fixture::resources(&paths.root, 30);
    if options.allow_remote_references {
        config.resources.memory_mb = 20 * 1024;
    }
    if fresh {
        config.extract.executable = options.executable.display().to_string();
    }
    run.remote_files = vec![RemoteFile {
        url: "https://example.invalid/qualification-seed.sra".into(),
        md5: None,
        bytes: Some(archive.bytes),
        kind: RemoteFileKind::Sra,
        basename: "archive.sra".into(),
    }];
    let db = if fresh {
        let db = archive_fixture::create_project(paths, &config, &mut run)?;
        seed(&db, paths, &config, &run, archive)?;
        db
    } else {
        let db = Database::open(&paths.root)?;
        run.project_id = db.project_id().into();
        db.recover_jobs()?;
        db.recover_generations()?;
        let existing = db
            .get_run_for_ingest("RUN1")?
            .context("qualification run missing")?;
        if existing.library_layout != run.library_layout
            || existing.remote_files != run.remote_files
        {
            bail!("existing qualification project has a different source or layout");
        }
        db
    };
    let (download, selected) = selected_archive(&db, &run, &config)?
        .context("qualification seed must have one archive")?;
    if selected.checksum != archive.checksum || selected.bytes != archive.bytes {
        bail!("qualification archive differs from the existing seed");
    }
    if let Some(history) = history {
        for index in 0..history.get() {
            seed_history(&db, paths, &run, &selected, index)?;
        }
        return Ok(());
    }
    let lease = archive_fixture::extraction_lease(&db, &run.run_accession)?;
    let head = archive_fixture::extract(lease, paths, &config, &run, &selected, options)?;
    assert!(db.verify_generation_head(&head)?);
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "generation":head, "lineage":db.generation_lineage(&head)?,
            "outputs":db.generation_output_artifacts(&head)?,
            "download_verified":db.verify_generation_head(&download)?,
            "run_state":db.get_run_for_ingest("RUN1")?.unwrap().state.as_str(),
            "job_state":db.list_job_attempts(1)?[0].state,
        }))?
    );
    Ok(())
}

pub(super) fn observe_source(paths: &ProjectPaths) -> Result<()> {
    let db = Database::open(&paths.root)?;
    let config = ProjectConfig::load(&paths.config_path)?;
    let run = db
        .get_run_for_ingest("RUN1")?
        .context("source calibration run missing")?;
    let source = ExtractionSource::capture(&db, &run, &config)?
        .context("source calibration has no current extraction")?;
    let validation = source.verify_current(&db, &run, &config, None, &Fence::never())?;
    db.atomic(|db| validation.verify_catalog(db, &run, &config))?;
    println!("{}", serde_json::to_string(source.outputs())?);
    Ok(())
}

fn seed_history(
    db: &Database,
    paths: &ProjectPaths,
    run: &RunRecord,
    archive: &ManifestArtifact,
    index: usize,
) -> Result<()> {
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_storage::jobs::JobStage::Extract,
        Some(&run.run_accession),
        &[RunState::ExtractPending, RunState::Verified],
    )?
    .context("historical extraction seed lease")?;
    let owned = lease.database();
    let fence = owned.job_fence();
    // Use distinct historical requests so the measured run must decode the real archive.
    let request = StageRequest::new(
        "extract",
        1,
        serde_json::json!({"calibration_history_variant": index}),
    )
    .with_inputs(vec![archive.into()]);
    let digest = request.digest()?;
    owned.set_job_request(&digest)?;
    let mut generation = Generation::begin(&owned, OutputGroup::Extract)?;
    let dir = generation.paths(paths)?.extract_run_dir(&run.run_accession);
    fs::create_dir_all(&dir)?;
    let roles: &[_] = if run.library_layout == LibraryLayout::Paired {
        &[
            (ArtifactKind::FastqR1, "RUN1_1.fastq"),
            (ArtifactKind::FastqR2, "RUN1_2.fastq"),
        ]
    } else {
        &[(ArtifactKind::FastqSingle, "RUN1.fastq")]
    };
    let mut records = Vec::new();
    for &(kind, name) in roles {
        let path = dir.join(name);
        fs::write(&path, format!("@history-{index}\nACGT\n+\nIIII\n"))?;
        let file = ManifestArtifact::snapshot_checked(kind.as_str(), &path, &fence)?;
        records.push(ArtifactRecord::local(
            db.project_id(),
            Some(&run.run_accession),
            kind,
            file,
        ));
    }
    Publication::new(&mut generation, &request, std::slice::from_ref(archive)).commit(
        &records,
        &fence,
        |_| Ok(()),
        |db, ()| db.set_run_state(&run.run_accession, RunState::Verified, None),
    )?;
    lease.finish(JobOutcome::Succeeded, None)
}

fn seed(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
) -> Result<()> {
    let lease = archive_fixture::download_lease(db, run)?;
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            paths.root.clone(),
            "download",
            lease.attempt_id(),
            Some(&run.run_accession),
        ),
    )?;
    let owner = lease.database();
    let _claim = resources.reserve(
        "seed",
        ResourceRequest::on_disk(
            1,
            64 * 1024 * 1024,
            paths.root.clone(),
            archive
                .bytes
                .checked_add(4 * 1024 * 1024)
                .context("seed size overflow")?,
        ),
        &owner.job_fence(),
    )?;
    archive_fixture::seed_archive(
        lease,
        paths,
        config,
        run,
        std::slice::from_ref(archive),
        |path, fence| {
            let mut reader = archive.reader_checked(fence)?;
            let mut file = fs::File::create_new(path)?;
            std::io::copy(&mut reader, &mut file)?;
            reader.finish()?;
            file.sync_all()?;
            Ok(())
        },
    )?;
    Ok(())
}
