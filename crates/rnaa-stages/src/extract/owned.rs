//! Owned extraction publication. Scheduler routing is deliberately a separate layer.
use super::*;
use crate::download::ReqwestDownloader;
use rnaa_core::{
    ArtifactRecord, Database, ProjectConfig, RunState,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    resources::ReservationOwner,
    util::now_rfc3339,
};

/// Consume an extraction lease, preserving the previous selected result on every
/// error. Only an exact, verified selected download can supply the archive.
/// Cache selection requires the installed executable's exact bytes, even when
/// execution is unnecessary; operational limits do not change scientific identity.
pub fn extract_owned(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
) -> Result<GenerationHead> {
    let result = execute(&lease, paths, config, run, archive, options);
    match result {
        Ok(head) => {
            lease.finish(JobOutcome::Succeeded, None)?;
            Ok(head)
        }
        Err(error) => {
            if let Err(finish) = lease.finish(JobOutcome::Failed, Some(&format!("{error:#}"))) {
                return Err(error.context(format!("could not finalize extraction: {finish:#}")));
            }
            Err(error)
        }
    }
}

fn execute(
    lease: &JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
) -> Result<GenerationHead> {
    options.validate()?;
    validate_inputs(run, archive)?;
    let owned = lease.database();
    owned.check_job_scope("extract", Some(&run.run_accession))?;
    if fs::canonicalize(&paths.db_path)? != fs::canonicalize(owned.path())?
        || fs::canonicalize(&paths.root)?
            != fs::canonicalize(owned.path().parent().context("project has no root")?)?
    {
        bail!("extraction paths do not belong to the owning project");
    }
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: lease.attempt_id().into(),
            stage: "extract".into(),
            run_accession: Some(run.run_accession.clone()),
        },
    )?;
    let inspect = resources.reserve(
        "inspection",
        request(1, 64 * 1024 * 1024, &paths.root, META),
        &|| owned.check_job(),
    )?;
    let plan = owned
        .run_generation_metadata_plan(&run.run_accession)?
        .with_additional_metadata(META)?
        .with_config_file(&paths.config_path)?;
    drop(inspect);
    // Retain decoded requests/source witnesses and publication allowance across
    // extraction. CPU belongs to the active preparation, adapter or seal phase.
    let metadata = resources.reserve(
        "metadata",
        request(0, plan.memory_bytes, &paths.root, META),
        &|| owned.check_job(),
    )?;
    let db = owned.with_inspection_limits(plan.limits)?;
    let prepare = resources.reserve(
        "prepare",
        ResourceRequest {
            cpu_threads: 1,
            ..Default::default()
        },
        &|| db.check_job(),
    )?;
    let source = ArchiveSource::capture(&db, paths, config, run, archive)?;
    let executable = resolve(&options.executable)?;
    let size = fs::metadata(&executable)?.len();
    if size == 0 || size > 256 * 1024 * 1024 {
        bail!("xsra executable size is outside the supported envelope");
    }
    let tool = ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &executable, size, &|| {
        db.check_job()
    })?;
    let request = scientific_request(run, archive, &tool);
    let digest = request.digest()?;
    db.set_job_request(&digest)?;
    for head in
        db.generation_candidates(OutputGroup::Extract, "extract", &run.run_accession, &digest)?
    {
        db.check_job()?;
        let Some(reuse) = db.prepare_generation_reuse(&head)? else {
            continue;
        };
        let outputs = db.generation_output_artifacts(&head)?;
        // Reuse supplies actual FASTQs. A valid pruned producer alone cannot
        // satisfy a new extraction request's physical input requirement.
        if outputs.iter().any(|file| !Path::new(&file.path).is_file()) {
            continue;
        }
        let reuse = db.bind_generation_reuse(reuse, std::slice::from_ref(archive))?;
        source.verify_current(&db, paths, config, run, archive)?;
        verify_tool(&db, &tool)?;
        db.reattach_generation(reuse, |db| {
            source.verify_catalog(db, config, run)?;
            complete(db, run, true)
        })?;
        return Ok(head);
    }
    let mut generation = Generation::begin(&db, OutputGroup::Extract, "extract")?;
    let db = generation.admit_publication(metadata, plan.limits)?;
    let output_paths = generation.paths(paths)?;
    let keepalive = lease.child_keepalives()?;
    drop(prepare);
    let completed = XsraExtractor::new(archive, options, &resources, &|| db.check_job())
        .with_keepalive(&keepalive[0])
        .with_keepalive(&keepalive[1])
        .execute(run, &output_paths)?;
    let _seal_cpu = resources.reserve(
        "publication",
        ResourceRequest {
            cpu_threads: 1,
            ..Default::default()
        },
        &|| db.check_job(),
    )?;
    if completed.request.digest()? != digest || completed.tool != tool {
        bail!("extractor identity changed after request admission");
    }
    let mut records = Vec::new();
    for (kind, file) in completed
        .files
        .iter()
        .map(|file| {
            (
                file.artifact_kind,
                ManifestArtifact {
                    kind: file.artifact_kind.as_str().into(),
                    path: file.path.display().to_string(),
                    checksum_type: file.checksum_type.clone(),
                    checksum: file.checksum.clone(),
                    bytes: file.bytes,
                },
            )
        })
        .chain([(ArtifactKind::Manifest, completed.manifest)])
    {
        // Preserve the adapter's validated witnesses. Sealing/commit must refuse
        // any later rewrite, rather than blessing it with a new output digest.
        records.push(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some(run.run_accession.clone()),
            kind,
            path: file.path,
            blob_id: None,
            shared_path: None,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
            created_at: now_rfc3339(),
        });
    }
    generation.seal_request(
        &records
            .iter()
            .map(|record| PathBuf::from(&record.path))
            .collect::<Vec<_>>(),
        &request,
        std::slice::from_ref(archive),
    )?;
    source.verify_current(&db, paths, config, run, archive)?;
    verify_tool(&db, &tool)?;
    generation.commit(&records, |db| {
        source.verify_catalog(db, config, run)?;
        complete(db, run, false)
    })?;
    Ok(generation.head().clone())
}

fn verify_tool(db: &Database, tool: &ManifestArtifact) -> Result<()> {
    if !tool.matches_file_checked(|| db.check_job())? {
        bail!("xsra executable changed before extraction publication");
    }
    Ok(())
}

fn complete(db: &Database, run: &RunRecord, reused: bool) -> Result<()> {
    db.set_run_state(&run.run_accession, RunState::Verified, None)?;
    db.append_event(
        "extract",
        Some(&run.run_accession),
        "extracted FASTQs committed",
        serde_json::json!({"reused":reused}),
    )
}

struct ArchiveSource {
    head: GenerationHead,
}
impl ArchiveSource {
    fn capture(
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        run: &RunRecord,
        archive: &ManifestArtifact,
    ) -> Result<Self> {
        let head = db
            .generation_head(OutputGroup::Download, &run.run_accession)?
            .context("extraction requires a committed download archive")?;
        let source = Self { head };
        source.verify_current(db, paths, config, run, archive)?;
        let files = db.generation_output_artifacts(&source.head)?;
        let archives = files
            .iter()
            .filter(|file| file.kind == "SRA")
            .collect::<Vec<_>>();
        if archives != vec![archive]
            || files
                .iter()
                .any(|file| !matches!(file.kind.as_str(), "SRA" | "MANIFEST"))
        {
            bail!("extraction requires the complete selected SRA-only download");
        }
        Ok(source)
    }
    fn verify_catalog(&self, db: &Database, config: &ProjectConfig, run: &RunRecord) -> Result<()> {
        db.check_job()?;
        let latest = db
            .get_run(&run.run_accession)?
            .context("extraction run disappeared")?;
        let current: ProjectConfig = serde_json::from_str(&db.project()?.config_json)?;
        if latest.project_id != db.project_id()
            || latest.project_id != run.project_id
            || latest.library_layout != run.library_layout
            || config.download.prefer != current.download.prefer
            || self.head.request_sha256
                != ReqwestDownloader.source_request_digest(&latest, current.download.prefer)?
            || self.head.request_sha256
                != ReqwestDownloader.source_request_digest(run, config.download.prefer)?
            || db
                .generation_head(OutputGroup::Download, &run.run_accession)?
                .as_ref()
                != Some(&self.head)
        {
            bail!("archive source selection or layout changed during extraction");
        }
        Ok(())
    }
    fn verify_current(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        run: &RunRecord,
        archive: &ManifestArtifact,
    ) -> Result<()> {
        self.verify_catalog(db, config, run)?;
        if db
            .load_inspection_config(&paths.config_path)?
            .download
            .prefer
            != config.download.prefer
            || !db.verify_generation_head(&self.head)?
            || !archive.matches_file_checked(|| db.check_job())?
        {
            bail!("selected archive or source policy failed extraction verification");
        }
        Ok(())
    }
}
