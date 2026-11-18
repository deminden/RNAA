//! Qualification seed, not a replacement for RNAA's download/scheduler workflow.
use super::*;
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RemoteFile, RemoteFileKind,
    config::DownloadPreference,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome},
    resources::DiskRequest,
    util::now_rfc3339,
};
use rnaa_stages::{download::ReqwestDownloader, extract::extract_owned};
use std::io::{Read, Write};

pub(super) fn qualify(
    paths: &ProjectPaths,
    mut run: RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
) -> Result<()> {
    let fresh = !paths.db_path.exists();
    let mut config = if fresh {
        ProjectConfig::default()
    } else {
        ProjectConfig::load(&paths.config_path)?
    };
    config.download.prefer = DownloadPreference::Sra;
    config.resources = ResourceConfig {
        pool_root: paths.root.join("pool").display().to_string(),
        cpu_threads: 3,
        memory_mb: 2048,
        disk_headroom_mb: 0,
        wait_seconds: 30,
    };
    let db = if fresh {
        Database::create(&paths.root, &config)?
    } else {
        Database::open(&paths.root)?
    };
    if fresh {
        config.save(&paths.config_path)?;
    }
    run.project_id = db.project_id().into();
    run.remote_files = vec![RemoteFile {
        url: "https://example.invalid/qualification-seed.sra".into(),
        md5: None,
        bytes: Some(archive.bytes),
        kind: RemoteFileKind::Sra,
        basename: "archive.sra".into(),
    }];
    if fresh {
        db.upsert_run(&run)?;
        seed(&db, paths, &config, &run, archive)?;
    } else {
        db.recover_jobs()?;
        db.recover_generations()?;
        let existing = db.get_run("RUN1")?.context("qualification run missing")?;
        if existing.library_layout != run.library_layout
            || existing.remote_files != run.remote_files
        {
            bail!("existing qualification project has a different source or layout");
        }
    }
    let download = db
        .generation_head(OutputGroup::Download, "RUN1")?
        .context("download seed missing")?;
    let archives = db
        .generation_output_artifacts(&download)?
        .into_iter()
        .filter(|file| file.kind == "SRA")
        .collect::<Vec<_>>();
    let [selected] = archives.as_slice() else {
        bail!("qualification seed must have one archive");
    };
    if selected.checksum != archive.checksum || selected.bytes != archive.bytes {
        bail!("qualification archive differs from the existing seed");
    }
    let lease = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Extract,
        Some("RUN1"),
        &[
            RunState::Downloaded,
            RunState::Verified,
            RunState::ExtractFailed,
        ],
    )?
    .context("extraction owner is live, unexpired, or not ready; retry after recovery")?;
    let head = extract_owned(lease, paths, &config, &run, selected, options)?;
    assert!(db.verify_generation_head(&head)?);
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "generation":head, "lineage":db.generation_lineage(&head)?,
            "outputs":db.generation_output_artifacts(&head)?,
            "download_verified":db.verify_generation_head(&download)?,
            "run_state":db.get_run("RUN1")?.unwrap().state.as_str(),
            "job_state":db.list_job_attempts(1)?[0].state,
        }))?
    );
    Ok(())
}

fn seed(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
) -> Result<()> {
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::Download,
        Some("RUN1"),
        &[RunState::Verified],
    )?
    .context("download seed lease")?;
    let db = lease.database();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: paths.root.clone(),
            attempt_id: lease.attempt_id().into(),
            stage: "download".into(),
            run_accession: Some("RUN1".into()),
        },
    )?;
    let _claim = resources.reserve(
        "seed",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: archive
                    .bytes
                    .checked_add(4 * 1024 * 1024)
                    .context("seed size overflow")?,
            }],
        },
        &|| db.check_job(),
    )?;
    let digest = ReqwestDownloader.source_request_digest(run, config.download.prefer)?;
    db.set_job_request(&digest)?;
    let mut generation = Generation::begin(&db, OutputGroup::Download, "download")?;
    let path = generation
        .paths(paths)?
        .raw_run_dir("RUN1")
        .join("archive.sra");
    fs::create_dir_all(path.parent().unwrap())?;
    let mut reader = archive.reader_checked(|| db.check_job())?;
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&path)?;
    let mut buffer = [0_u8; 65536];
    loop {
        db.check_job()?;
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        file.write_all(&buffer[..n])?;
    }
    reader.finish()?;
    file.sync_all()?;
    let snapshot = ManifestArtifact::snapshot("SRA", &path)?;
    generation.seal_with_inputs(
        std::slice::from_ref(&path),
        &digest,
        std::slice::from_ref(archive),
    )?;
    generation.commit(
        &[ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some("RUN1".into()),
            kind: ArtifactKind::Sra,
            path: snapshot.path,
            blob_id: None,
            shared_path: None,
            checksum_type: snapshot.checksum_type,
            checksum: snapshot.checksum,
            bytes: snapshot.bytes,
            created_at: now_rfc3339(),
        }],
        |db| db.set_run_state("RUN1", RunState::Downloaded, None),
    )?;
    lease.finish(JobOutcome::Succeeded, None)
}
