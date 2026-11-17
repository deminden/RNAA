//! Owned extraction publication. Scheduler routing is deliberately a separate layer.
use super::*;
use crate::download::ReqwestDownloader;
use rnaa_core::{
    Database, ProjectConfig, RunState,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    resources::ReservationOwner,
};

pub const EXTRACTION_SOURCE_STAGE: &str = "extract_source";

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReadDemand {
    Physical,
    Evidence,
}
impl ReadDemand {
    fn stage(self) -> &'static str {
        match self {
            Self::Physical => "extract",
            Self::Evidence => EXTRACTION_SOURCE_STAGE,
        }
    }
}

/// Consume an extraction lease, preserving the previous selected result on every
/// error. Only an exact, verified selected download can supply the archive.
/// Cache selection requires the installed executable's exact bytes, even when
/// execution is unnecessary; operational limits do not change scientific identity.
pub fn extract_owned(
    lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
) -> Result<GenerationHead> {
    let result = execute(
        &lease,
        paths,
        config,
        run,
        archive,
        options,
        ReadDemand::Physical,
    );
    finish(lease, result)?.context("physical extraction returned no generation")
}

/// Select verified read provenance, including receipt-authorized pruned FASTQs.
/// The owning `extract_source` attempt preserves run progress. None is a cache
/// miss; physical reconstruction remains the responsibility of `extract_owned`.
pub fn select_source_owned(
    lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &XsraOptions,
) -> Result<Option<GenerationHead>> {
    let result = execute(
        &lease,
        paths,
        config,
        run,
        archive,
        options,
        ReadDemand::Evidence,
    );
    finish(lease, result)
}

fn finish<T>(mut lease: JobLease, result: Result<T>) -> Result<T> {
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
    demand: ReadDemand,
) -> Result<Option<GenerationHead>> {
    options.validate()?;
    validate_inputs(run, archive)?;
    let owned = lease.database();
    owned.check_job_scope(demand.stage(), Some(&run.run_accession))?;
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
            stage: demand.stage().into(),
            run_accession: Some(run.run_accession.clone()),
        },
    )?;
    let keepalives = lease.child_keepalives()?;
    let work = Work {
        db: &owned,
        paths,
        config,
        run,
        archive,
        options,
        resources: &resources,
        writer: &keepalives[0],
        maintenance: &keepalives[1],
    };
    let plan = work.plan()?;
    if let Some(head) = work.try_reuse(plan, demand)? {
        return Ok(Some(head));
    }
    if demand == ReadDemand::Evidence {
        return Ok(None);
    }
    if options.max_cpu_threads < 3 {
        bail!(
            "SRA decoding needs a worker budget of at least 3 (native tool, guardian and parent)"
        );
    }
    ReqwestDownloader::wait_for_active_storage(
        &owned,
        paths,
        config,
        &resources,
        &run.run_accession,
    )?;
    let plan = work.plan()?;
    let peak = options.memory_bytes()?.max(64 * 1024 * 1024);
    if plan
        .memory_bytes
        .checked_add(peak)
        .context("extraction memory estimate overflows")?
        > resources.limits().memory_bytes
    {
        bail!(
            "extraction metadata and execution cannot fit the declared shared memory capacity; increase resources.memory_mb or reduce extractor limits"
        );
    }
    let executable = resolve(&options.executable)?;
    let size = fs::metadata(executable)?.len();
    if size == 0 || size > 256 * 1024 * 1024 {
        bail!("xsra executable size is outside the supported envelope");
    }
    let freeze = archive
        .bytes
        .checked_add(size)
        .and_then(|n| n.checked_add(META))
        .context("extractor freeze bytes overflow")?;
    let mut claims = resources.reserve_bundle(
        vec![
            ("metadata", request(0, plan.memory_bytes, &paths.root, META)),
            (
                "execution",
                request(
                    3,
                    peak,
                    &paths.root,
                    freeze.max(WINDOW.min(options.max_output_bytes) + META),
                ),
            ),
        ],
        &|| owned.check_job(),
    )?;
    let execution = claims.pop().context("execution allowance missing")?;
    let metadata = claims.pop().context("metadata allowance missing")?;
    work.publish(plan, metadata, execution).map(Some)
}

struct Work<'a> {
    db: &'a Database,
    paths: &'a ProjectPaths,
    config: &'a ProjectConfig,
    run: &'a RunRecord,
    archive: &'a ManifestArtifact,
    options: &'a XsraOptions,
    resources: &'a ExecutionResources,
    writer: &'a File,
    maintenance: &'a File,
}
impl Work<'_> {
    fn plan(&self) -> Result<rnaa_core::generations::GenerationMetadataPlan> {
        let _inspect = self.resources.reserve(
            "inspection",
            request(1, 64 * 1024 * 1024, &self.paths.root, META),
            &|| self.db.check_job(),
        )?;
        self.db
            .run_generation_metadata_plan(&self.run.run_accession)?
            .with_additional_metadata(META)?
            .with_config_file(&self.paths.config_path)
    }
    fn tool(&self, db: &Database) -> Result<ManifestArtifact> {
        let executable = resolve(&self.options.executable)?;
        let size = fs::metadata(&executable)?.len();
        if size == 0 || size > 256 * 1024 * 1024 {
            bail!("xsra executable size is outside the supported envelope");
        }
        ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &executable, size, &|| db.check_job())
    }
    fn try_reuse(
        &self,
        plan: rnaa_core::generations::GenerationMetadataPlan,
        demand: ReadDemand,
    ) -> Result<Option<GenerationHead>> {
        let _metadata = self.resources.reserve(
            "cache-metadata",
            request(0, plan.memory_bytes, &self.paths.root, META),
            &|| self.db.check_job(),
        )?;
        let db = self.db.with_inspection_limits(plan.limits)?;
        let _cpu = self.resources.reserve(
            "cache-verify",
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
            &|| db.check_job(),
        )?;
        let source = ArchiveSource::capture(&db, self.paths, self.config, self.run, self.archive)?;
        let tool = self.tool(&db)?;
        let request = scientific_request(self.run, self.archive, &tool);
        let digest = request.digest()?;
        db.set_job_request(&digest)?;
        for head in db.generation_candidates(
            OutputGroup::Extract,
            "extract",
            &self.run.run_accession,
            &digest,
        )? {
            db.check_job()?;
            let Some(reuse) = db.prepare_generation_reuse(&head)? else {
                continue;
            };
            let files = db.generation_output_artifacts(&head)?;
            let Some(outputs) = super::source::read_outputs(&files, self.run.library_layout) else {
                continue;
            };
            let present = outputs.iter().all(|file| Path::new(&file.path).is_file());
            if demand == ReadDemand::Physical && !present {
                continue;
            }
            let reuse = db.bind_generation_reuse(reuse, std::slice::from_ref(self.archive))?;
            source.verify_current(&db, self.paths, self.config, self.run, self.archive)?;
            verify_tool(&db, self.options, &tool)?;
            db.reattach_generation(reuse, |db| {
                source.verify_catalog(db, self.config, self.run)?;
                if demand == ReadDemand::Physical {
                    complete(db, self.run, true)
                } else {
                    db.append_event(
                        EXTRACTION_SOURCE_STAGE,
                        Some(&self.run.run_accession),
                        "selected extraction source evidence",
                        serde_json::json!({
                            "generation_id":head.generation_id,"physical_reads_present":present,
                        }),
                    )
                }
            })?;
            return Ok(Some(head));
        }
        Ok(None)
    }
    fn publish(
        &self,
        plan: rnaa_core::generations::GenerationMetadataPlan,
        metadata: ResourceReservation,
        execution: ResourceReservation,
    ) -> Result<GenerationHead> {
        let mut generation = Generation::begin(self.db, OutputGroup::Extract, "extract")?;
        let db = self.db.with_inspection_limits(plan.limits)?;
        // Decode only after admission, so these observations also drop before
        // the generation returns its publication allowance on every exit path.
        let source = ArchiveSource::capture(&db, self.paths, self.config, self.run, self.archive)?;
        let tool = self.tool(&db)?;
        let request = scientific_request(self.run, self.archive, &tool);
        let digest = request.digest()?;
        db.set_job_request(&digest)?;
        let output_paths = generation.paths(self.paths)?;
        let completed = self.extract(&db, &output_paths, self.maintenance, execution)?;
        let cpu = self.resources.reserve(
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
        let outputs = completed
            .files
            .iter()
            .map(|file| (file.artifact_kind, file.path.clone()))
            .chain([(
                ArtifactKind::Manifest,
                PathBuf::from(&completed.manifest.path),
            )])
            .collect::<Vec<_>>();
        drop(completed);
        let control = rnaa_core::util::json_size_checked(
            &(
                &request,
                &tool,
                &source.head,
                self.run,
                self.config,
                self.archive,
                &self.options.executable,
                &outputs,
            ),
            &|| db.check_job(),
        )?
        .checked_mul(32)
        .and_then(|n| n.checked_add(128 * 1024))
        .context("extraction publication control overflow")?;
        let prepared = crate::payload_publication::prepare(
            &db,
            &mut generation,
            self.paths,
            self.config,
            crate::payload_publication::Payload {
                outputs: &outputs,
                resources: self.resources,
                claims: vec![metadata, cpu],
                control_bytes: control,
            },
            &|| db.check_job(),
            &|bounded, _| {
                source.verify_current(bounded, self.paths, self.config, self.run, self.archive)?;
                verify_tool(bounded, self.options, &tool)
            },
        )?;
        generation.seal_request(
            &outputs
                .iter()
                .map(|(_, path)| path.clone())
                .collect::<Vec<_>>(),
            &request,
            std::slice::from_ref(self.archive),
        )?;
        prepared.validate()?;
        source.verify_current(
            &prepared.db,
            self.paths,
            self.config,
            self.run,
            self.archive,
        )?;
        verify_tool(&prepared.db, self.options, &tool)?;
        generation.commit_prepared(
            &prepared.records,
            |db| prepared.register(db),
            |db| {
                prepared.validate()?;
                source.verify_catalog(db, self.config, self.run)?;
                complete(db, self.run, false)
            },
        )?;
        prepared.finish()?;
        Ok(generation.head().clone())
    }
    fn extract(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        maintenance: &File,
        execution: ResourceReservation,
    ) -> Result<CompletedExtraction> {
        XsraExtractor::new(self.archive, self.options, self.resources, &|| {
            db.check_job()
        })
        .with_keepalive(maintenance)
        .with_keepalive(self.writer)
        .execute_admitted(self.run, paths, Some(execution))
    }
}

fn verify_tool(db: &Database, options: &XsraOptions, tool: &ManifestArtifact) -> Result<()> {
    if !tool_current(options, tool, &|| db.check_job())? {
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
            || config.extract != current.extract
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
        let disk = db.load_inspection_config(&paths.config_path)?;
        if disk.download.prefer != config.download.prefer
            || disk.extract != config.extract
            || !db.verify_generation_head(&self.head)?
            || !archive.matches_file_checked(|| db.check_job())?
        {
            bail!("selected archive or source policy failed extraction verification");
        }
        Ok(())
    }
}
