//! Owned extraction publication. Scheduler routing is deliberately a separate layer.
use super::*;
use crate::{download, quant::direct};
use anyhow::bail;
use rnaa_storage::{
    Database, ProjectConfig, RunState,
    error::Condition,
    generations::{Generation, GenerationHead, GenerationMetadataPlan, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage, lifecycle},
    resources::ExecutionResources,
    resources::ReservationOwner,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ReadDemand {
    /// Select existing reads or decode the archive and publish them.
    Physical,
    /// Select verified provenance, including reads pruned by a committed consumer.
    Evidence,
}
impl ReadDemand {
    fn stage(self) -> JobStage {
        match self {
            Self::Physical => JobStage::Extract,
            Self::Evidence => JobStage::ExtractSource,
        }
    }
}

/// Consume the lease for the requested mode. The archive must match the
/// verified selected download, and an error preserves the previous result.
/// An evidence-only cache miss returns `None` and preserves run progress.
pub fn extract_owned(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &ExtractOptions,
    demand: ReadDemand,
) -> Result<Option<GenerationHead>> {
    let result = execute(&lease, paths, config, run, archive, options, demand);
    if demand == ReadDemand::Physical
        && let Err(error) = &result
    {
        // Keep the kind of failure for reports. A job that lost its ownership
        // cannot write, and its successor reports instead.
        let _ = lease.database().append_event(
            "extract",
            Some(&run.run_accession),
            "extraction failed",
            serde_json::json!({
                "error": format!("{error:#}"),
                "error_condition": rnaa_storage::error::condition(error),
                "failure": rnaa_storage::error::Failure::of(error),
            }),
        );
    }
    let head = lease.finish_result(result, |_| JobOutcome::Succeeded)?;
    if demand == ReadDemand::Physical && head.is_none() {
        bail!("physical extraction returned no generation");
    }
    Ok(head)
}

fn execute(
    lease: &JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    archive: &ManifestArtifact,
    options: &ExtractOptions,
    demand: ReadDemand,
) -> Result<Option<GenerationHead>> {
    let split = download::joined_fastq_selected(run, config.download.prefer);
    if !split {
        options.validate()?;
    }
    validate_inputs(run, archive)?;
    let mut options = options.clone();
    options.disk_wait = std::time::Duration::from_secs(config.resources.wait_seconds);
    let options = &options;
    let owned = lease.database();
    let stage = demand.stage();
    owned.check_job_scope(stage, Some(&run.run_accession))?;
    let project_root = fs::canonicalize(&paths.root)?;
    if fs::canonicalize(&paths.db_path)? != fs::canonicalize(owned.path())?
        || project_root != owned.canonical_project_root()?
    {
        bail!("extraction paths do not belong to the owning project");
    }
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            project_root,
            stage.as_str(),
            lease.attempt_id(),
            Some(&run.run_accession),
        ),
    )?;
    let fence = owned.job_fence();
    let work = Work {
        db: &owned,
        fence: &fence,
        paths,
        config,
        run,
        archive,
        options,
        resources: &resources,
        split,
    };
    if (demand == ReadDemand::Evidence
        || owned.has_generation_history(OutputGroup::Extract, "extract", &run.run_accession)?)
        && let Some(head) = work.try_reuse(&work.plan()?, demand)?
    {
        return Ok(Some(head));
    }
    if demand == ReadDemand::Evidence {
        return Ok(None);
    }
    download::wait_for_active_storage(
        &owned,
        paths,
        config,
        &resources,
        &run.run_accession,
        &fence,
    )?;
    let trims = config.quant.preprocess && run.library_layout != LibraryLayout::PairedJoined;
    let decoding = if split {
        None
    } else {
        let limits = config.resources.limits()?;
        Some(Decoding::new(
            Path::new(&archive.path),
            options,
            limits,
            trims,
        )?)
    };
    let trimming = match decoding {
        Some(decoding) => {
            // One CPU of the machine stays free for downloads, so that trimming never
            // makes a run wait that could be decoded.
            let spare_cpu = options
                .max_cpu_threads
                .min(config.resources.limits()?.cpu_threads.saturating_sub(1))
                .saturating_sub(decoding.threads);
            Trimmer::new(run, config, spare_cpu)?.map(|trimmer| (trimmer, spare_cpu))
        }
        None => None,
    };
    let trimming = trimming.as_ref().map(|(trimmer, cpu)| (trimmer, *cpu));
    work.produce(decoding, trimming).map(Some)
}

struct Work<'a> {
    db: &'a Database,
    fence: &'a Fence<'a>,
    paths: &'a ProjectPaths,
    config: &'a ProjectConfig,
    run: &'a RunRecord,
    archive: &'a ManifestArtifact,
    options: &'a ExtractOptions,
    resources: &'a ExecutionResources,
    /// The archive is a FASTQ file with joined mates, which needs no tool.
    split: bool,
}

struct Plan {
    metadata: GenerationMetadataPlan,
    request: StageRequest<ExtractSettings>,
    digest: String,
    /// Requests of the run that xsra answered with the same reads.
    earlier: Vec<String>,
}

impl Work<'_> {
    /// Decode the archive, and trim its reads on the way if asked and if the
    /// memory allows it.
    fn produce(
        &self,
        decoding: Option<Decoding>,
        trimming: Option<(&Trimmer, u64)>,
    ) -> Result<GenerationHead> {
        let plan = self.plan()?;
        let (cpu, memory) = match decoding {
            Some(decoding) => (decoding.threads, decoding.memory),
            None => (
                split::cpu_threads(self.options),
                split::memory_bytes(self.options)?,
            ),
        };
        let peak = memory.max(64 * 1024 * 1024);
        let needed = plan
            .metadata
            .memory_bytes
            .checked_add(peak)
            .context("extraction memory estimate overflows")?;
        let capacity = self.resources.limits().memory_bytes;
        if needed > capacity {
            return Err(Condition::ResourceRefused.with_message(
                "extraction metadata and execution cannot fit the declared shared memory capacity; increase resources.memory_mb",
            ));
        }
        let trimming = trimming
            .map(|(trimmer, cpu)| (trimmer, trimmer.request(&self.paths.root, cpu)))
            .filter(|(_, request)| request.memory_bytes <= capacity - needed);
        let mut phases = vec![
            (
                "metadata",
                request(0, plan.metadata.memory_bytes, &self.paths.root, META),
            ),
            (
                "execution",
                request(cpu, peak, &self.paths.root, WINDOW + META),
            ),
        ];
        phases.extend(
            trimming
                .iter()
                .map(|(_, request)| ("trimming", request.clone())),
        );
        let mut claims = self.resources.reserve_bundle(phases, self.fence)?;
        let trimming = trimming
            .map(|(trimmer, _)| {
                Ok::<_, anyhow::Error>((
                    trimmer,
                    claims.pop().context("trimming allowance missing")?,
                ))
            })
            .transpose()?;
        let execution = claims.pop().context("execution allowance missing")?;
        let metadata = claims.pop().context("metadata allowance missing")?;
        self.publish(plan, decoding, metadata, execution, trimming)
    }

    fn plan(&self) -> Result<Plan> {
        let _inspect = self.resources.reserve(
            "inspection",
            request(1, 64 * 1024 * 1024, &self.paths.root, META),
            self.fence,
        )?;
        let request = scientific_request(self.run, self.archive, self.split);
        let digest = request.digest()?;
        let subject = &self.run.run_accession;
        let mut earlier = Vec::new();
        for known in self
            .db
            .generation_requests(OutputGroup::Extract, "extract", subject)?
        {
            if let Some(stored) = self.db.scientific_request(&known)?
                && from_xsra(&request, &stored)?
            {
                earlier.push(known);
            }
        }
        let requests: Vec<&str> = std::iter::once(&digest)
            .chain(&earlier)
            .map(String::as_str)
            .collect();
        let metadata = self
            .db
            .extraction_metadata_plan(subject, &requests)?
            .with_config_file(&self.paths.config_path)?;
        Ok(Plan {
            metadata,
            request,
            digest,
            earlier,
        })
    }
    fn try_reuse(&self, plan: &Plan, demand: ReadDemand) -> Result<Option<GenerationHead>> {
        let _metadata = self.resources.reserve(
            "cache-metadata",
            request(0, plan.metadata.memory_bytes, &self.paths.root, META),
            self.fence,
        )?;
        let db = self.db.with_inspection_limits(plan.metadata.limits)?;
        let _cpu =
            self.resources
                .reserve("cache-verify", ResourceRequest::compute(1, 0), self.fence)?;
        let source = ArchiveSource::capture(&db, self)?;
        let requests: Vec<&str> = std::iter::once(&plan.digest)
            .chain(&plan.earlier)
            .map(String::as_str)
            .collect();
        for head in db.generation_candidates(
            OutputGroup::Extract,
            "extract",
            &self.run.run_accession,
            &requests,
        )? {
            self.fence.poll()?;
            let Some((reuse, read_count)) = db.prepare_matching_reuse(
                &head,
                self.fence,
                demand == ReadDemand::Evidence,
                |candidate, _| {
                    let roles = candidate.records.iter().map(|record| record.kind.as_str());
                    Ok(super::source::sealed_read_count(
                        roles,
                        self.run.library_layout,
                    ))
                },
            )?
            else {
                continue;
            };
            let present = reuse.artifact_count() == read_count + 1;
            let reuse =
                db.bind_generation_reuse(reuse, std::slice::from_ref(self.archive), self.fence)?;
            source.verify_current(&db, self)?;
            db.set_job_request(&head.request_sha256)?;
            db.reattach_generation(reuse, self.fence, |db| {
                source.verify_catalog(db, self.config, self.run)?;
                if demand == ReadDemand::Physical {
                    complete(db, self.run, true)
                } else {
                    db.append_event(
                        JobStage::ExtractSource.as_str(),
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
    /// Decode the archive. If its reads cannot be trimmed or mapped meanwhile, do it again
    /// with files in place of that step.
    fn decode(
        &self,
        request: (&StageRequest<ExtractSettings>, &str),
        output_paths: &ProjectPaths,
        extraction: &GenerationHead,
        decoding: Option<Decoding>,
        (execution, trimming): (ResourceReservation, Option<(&Trimmer, ResourceReservation)>),
    ) -> Result<(Vec<ManifestArtifact>, Option<Processed>, Option<Staging>)> {
        let trimmer = trimming.as_ref().map(|(trimmer, _)| *trimmer);
        let decode = |execution, trimming| {
            Extractor {
                trims: self.config.quant.preprocess,
                db: self.db,
                archive: self.archive,
                options: self.options,
                decoding,
                fence: self.fence,
            }
            .execute_admitted(self.run, output_paths, execution, request, trimming)
        };
        let mut phases = vec![("execution", execution.snapshot().requested.clone())];
        phases.extend(
            trimming
                .iter()
                .map(|(_, guard)| ("trimming", guard.snapshot().requested.clone())),
        );
        let mut mapping = self.options.direct.as_ref().map(|direct| Mapping {
            direct,
            config: self.config,
            resources: self.resources,
            root: &self.paths.root,
            extraction: &extraction.generation_id,
        });
        let (mut execution, mut guard) = (execution, trimming.map(|(_, guard)| guard));
        loop {
            let staging = guard
                .is_some()
                .then(|| Staging::create(self.paths, extraction))
                .transpose()?;
            let trimming =
                trimmer
                    .zip(guard)
                    .zip(staging.as_ref())
                    .map(|((trimmer, guard), staging)| Trimming {
                        trimmer,
                        guard,
                        directory: staging.directory().into(),
                        disk_wait: self.options.disk_wait,
                        mapping,
                    });
            let error = match decode(execution, trimming) {
                Ok((outputs, processed)) => return Ok((outputs, processed, staging)),
                Err(error) => error,
            };
            let instead = match error.downcast_ref() {
                Some(StreamingFailed::Mapping(_)) => {
                    mapping = None;
                    "storing the trimmed reads instead"
                }
                Some(StreamingFailed::Trimming(_)) => {
                    phases.truncate(1);
                    "extracting to files instead"
                }
                None => return Err(error),
            };
            tracing::warn!(run = %self.run.run_accession, %error, "{instead}");
            self.fence.check_now()?;
            drop(staging);
            fs::remove_dir_all(output_paths.extract_run_dir(&self.run.run_accession))?;
            let mut claims = self
                .resources
                .reserve_bundle(phases.clone(), self.fence)?
                .into_iter();
            execution = claims.next().context("execution allowance missing")?;
            guard = claims.next();
        }
    }
    fn publish(
        &self,
        plan: Plan,
        decoding: Option<Decoding>,
        metadata: ResourceReservation,
        execution: ResourceReservation,
        trimming: Option<(&Trimmer, ResourceReservation)>,
    ) -> Result<GenerationHead> {
        let Plan {
            metadata: planned,
            request,
            digest,
            earlier: _,
        } = plan;
        let mut generation = Generation::begin(self.db, OutputGroup::Extract)?;
        let db = self.db.with_inspection_limits(planned.limits)?;
        // Decode only after admission, so these observations also drop before
        // the generation returns its publication allowance on every exit path.
        let source = ArchiveSource::capture(&db, self)?;
        db.set_job_request(&digest)?;
        let output_paths = generation.paths(self.paths)?;
        let trimmer = trimming.as_ref().map(|(trimmer, _)| *trimmer);
        let (outputs, processed, staging) = self.decode(
            (&request, &digest),
            &output_paths,
            generation.head(),
            decoding,
            (execution, trimming),
        )?;
        // Without trimmed reads the outputs are files.
        let mut mapped = None;
        let staging = if let (Some(staging), Some(trimmer), Some(processed)) =
            (staging, trimmer, processed)
        {
            let reads: Vec<_> = outputs
                .iter()
                .filter(|file| file.is_raw_fastq())
                .cloned()
                .collect();
            staging.finish(trimmer, processed.trimmed, &reads, self.fence)?;
            mapped = processed.mapped;
            generation.record_streamed(reads)?;
            Some(staging)
        } else {
            None
        };
        let cpu =
            self.resources
                .reserve("publication", ResourceRequest::compute(1, 0), self.fence)?;
        let control = crate::payload_publication::control_bytes(
            &(
                &request,
                &source.head,
                self.run,
                self.config,
                self.archive,
                &outputs,
            ),
            128 * 1024,
            self.fence,
        )?;
        let verify_current = |db: &Database| source.verify_current(db, self);
        let prepared = crate::payload_publication::prepare(
            &db,
            &mut generation,
            self.paths,
            &self.config.storage.shared_root,
            crate::payload_publication::Payload {
                outputs: &outputs,
                resources: self.resources,
                claims: vec![metadata, cpu],
                control_bytes: control,
                source_verification_bytes: 0,
            },
            self.fence,
            &|bounded, _| verify_current(bounded),
        )?;
        // Release the generation's work claim before its retained control.
        let mut generation = generation;
        // The run is ready for the next step as soon as the extraction is committed.
        let (root, accession) = (&self.paths.root, &self.run.run_accession);
        match mapped {
            Some(mapped) => direct::keep(root, accession, mapped),
            None => direct::forget(root, accession),
        }
        let committed = prepared.commit(
            lifecycle::Publication::new(
                &mut generation,
                &request,
                std::slice::from_ref(self.archive),
            ),
            self.fence,
            |_| verify_current(&prepared.db),
            |db, ()| {
                source.verify_catalog(db, self.config, self.run)?;
                complete(db, self.run, false)
            },
        );
        if let Err(error) = committed {
            direct::forget(root, accession);
            return Err(error);
        }
        if let Some(staging) = staging {
            staging.keep();
        }
        Ok(generation.head().clone())
    }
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
    fn capture(db: &Database, work: &Work<'_>) -> Result<Self> {
        let (head, files) = db
            .selected_generation_outputs(OutputGroup::Download, &work.run.run_accession)?
            .context("extraction requires a committed download archive")?;
        if head.request_sha256
            != download::source_request_digest(work.run, work.config.download.prefer)?
        {
            return Err(Condition::InputChanged
                .with_message("archive source selection or layout changed during extraction"));
        }
        if super::source::archive_output(&files) != Some(work.archive) {
            return Err(Condition::InvalidInput
                .with_message("extraction requires the complete selected SRA-only download"));
        }
        let source = Self { head };
        source.verify_current(db, work)?;
        Ok(source)
    }
    fn verify_catalog(&self, db: &Database, config: &ProjectConfig, run: &RunRecord) -> Result<()> {
        db.check_job()?;
        let current: ProjectConfig = db.catalog_config()?;
        if config.extract != current.extract
            || !super::source::download_is_current(
                db,
                run,
                config.download.prefer,
                current.download.prefer,
                &self.head,
            )?
        {
            return Err(Condition::InputChanged
                .with_message("archive source selection or layout changed during extraction"));
        }
        Ok(())
    }
    fn verify_current(&self, db: &Database, work: &Work<'_>) -> Result<()> {
        self.verify_catalog(db, work.config, work.run)?;
        db.verify_config_file(
            &work.paths.config_path,
            work.fence,
            "selected archive or source policy failed extraction verification",
            |baseline, disk| {
                let baseline = baseline.unwrap_or(work.config);
                Ok(disk.download.prefer == baseline.download.prefer
                    && disk.extract == baseline.extract
                    && db.verify_present_generation_output(&self.head, work.archive, work.fence)?)
            },
        )
    }
}
