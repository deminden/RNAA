//! Acquired-source planning, admitted native work and fenced publication.
use super::*;
use crate::http_transfer::TransferExecution;
use rnaa_storage::{
    Fence,
    generations::GenerationMetadataPlan,
    jobs::lifecycle::{self, OwnedStage, Stage, Step},
    resources::{ExecutionResources, ReservationSnapshot, ResourceReservation},
};
use serde::Serialize;
use serde_json::Value;
use std::{collections::BTreeMap, path::Path};

#[derive(Serialize)]
struct ReferenceParameters<'a> {
    request: &'a StageRequest<ReferenceSettings<'a>>,
    request_sha256: &'a str,
    transcript_source: &'a source::SourceSpec,
    gtf_source: &'a source::SourceSpec,
    checksum_catalog: &'a Option<Value>,
    mapping: annotation::MappingSummary,
    index_threads: usize,
    requested_index_threads: usize,
    http_sources: [&'a Option<crate::http_transfer::Checkpoint>; 2],
    resource_execution: ReferenceExecution<'a>,
}

#[derive(Serialize)]
struct ReferenceExecution<'a> {
    estimate: &'a planning::Plan,
    build_reservation: &'a ReservationSnapshot,
    source_transfers: [&'a Option<TransferExecution>; 2],
    build_report: IndexBuildSummary,
}

#[derive(Serialize)]
struct IndexBuildSummary {
    transcripts: usize,
    unitigs: usize,
    kmers: usize,
    minimizers: usize,
    edge_scratch_bytes: usize,
}

pub(super) fn run_reference(
    paths: &ProjectPaths,
    db: &Database,
    parent: &Database,
    config: &ProjectConfig,
    preparation: &Preparation<'_>,
    attempt: &str,
    parent_fence: &Fence<'_>,
) -> Result<ReferenceBundle> {
    let child_fence = db.job_fence();
    let fence = Fence::join(parent_fence, &child_fence);
    fence.check_now()?;
    lifecycle::run_owned(
        &OwnedStage {
            paths,
            db,
            attempt,
            fence: &fence,
        },
        ReferenceStage {
            parent,
            parent_fence,
            config,
            preparation,
        },
    )
}

struct ReferenceStage<'a> {
    parent: &'a Database,
    parent_fence: &'a Fence<'a>,
    config: &'a ProjectConfig,
    preparation: &'a Preparation<'a>,
}

struct ReferenceWork<'a> {
    stage: ReferenceStage<'a>,
    started: String,
    measurement: rnaa_runtime::metrics::Measurement,
    admission: ExecutionResources,
    cdna: source::MaterializedSource,
    gtf: source::MaterializedSource,
    source_copies: [ManifestArtifact; 2],
    generation: Generation,
    result: ReferenceBundle,
    workspace: PathBuf,
    plan: planning::Plan,
}

struct ComputedReference<'a> {
    output_witnesses: Vec<ManifestArtifact>,
    request: StageRequest<ReferenceSettings<'a>>,
    digest: String,
    build_guard: ResourceReservation,
    control_bytes: u64,
}

impl<'a> Stage for ReferenceStage<'a> {
    type Ready = ReferenceWork<'a>;
    type Computed = ComputedReference<'a>;
    type Output = ReferenceBundle;

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<Self::Ready, ReferenceBundle>> {
        let OwnedStage {
            paths,
            db,
            attempt,
            fence,
        } = *owned;
        let Self {
            parent_fence,
            config,
            preparation,
            ..
        } = self;
        // A competing producer may have committed between lookup and claim.
        if let Some(bundle) = reuse_reference(paths, db, config, preparation, fence, parent_fence)?
        {
            return Ok(Step::Complete(bundle));
        }
        let spec = preparation.spec;
        let started = now_rfc3339();
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let admission = rnaa_storage::resources::ExecutionResources::open(
            &config.resources,
            rnaa_storage::resources::ReservationOwner::new(
                fs::canonicalize(&paths.root)?,
                "refs",
                attempt,
                None,
            ),
        )?;
        let acquire = |source, kind| {
            acquire_source(
                source,
                kind,
                paths,
                config,
                &spec.reference_id,
                &admission,
                fence,
            )
        };
        let cdna = acquire(&spec.transcript_source, ArtifactKind::ReferenceCdna)?;
        let gtf = acquire(&spec.gtf_source, ArtifactKind::ReferenceGtf)?;
        fence.poll()?;
        let setup = admission.reserve(
            "planning_setup",
            rnaa_storage::resources::ResourceRequest::new(
                1,
                GenerationMetadataPlan::PROCESS_MEMORY_BYTES,
                vec![
                    rnaa_storage::resources::DiskRequest::new(
                        paths.generations_dir.clone(),
                        4 * 1024 * 1024,
                    ),
                    rnaa_storage::resources::DiskRequest::new(paths.root.clone(), 4 * 1024 * 1024),
                ],
            ),
            fence,
        )?;
        let generation = Generation::begin(db, OutputGroup::Refs)?;
        let pinned = generation.paths(paths)?;
        let result = bundle(&pinned, spec);
        let workspace = generation.head().payload_path.join(".rnaa_reference_work");
        fs::create_dir_all(&workspace)?;
        fs::create_dir_all(pinned.reference_dir(&spec.reference_id))?;
        drop(setup);
        let sources = [
            planning::SourceCopy {
                input: &cdna.input,
                path: &result.cdna_path,
            },
            planning::SourceCopy {
                input: &gtf.input,
                path: &result.gtf_path,
            },
        ];
        let plan = planning::Plan::inspect(sources, &config.refs, &admission, &workspace, fence)?;
        let source_copies = sources.map(planning::SourceCopy::witness);
        Ok(Step::Ready(ReferenceWork {
            stage: self,
            started,
            measurement,
            admission,
            cdna,
            gtf,
            source_copies,
            generation,
            result,
            workspace,
            plan,
        }))
    }

    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut ReferenceWork<'a>,
    ) -> Result<Step<ComputedReference<'a>, ReferenceBundle>> {
        let OwnedStage {
            paths, db, fence, ..
        } = *owned;
        let spec = ready.stage.preparation.spec;
        let config = ready.stage.config;
        let (admission, plan, result, workspace) = (
            &ready.admission,
            &ready.plan,
            &ready.result,
            &ready.workspace,
        );
        let (cdna, gtf) = (&ready.cdna, &ready.gtf);
        let build_guard = admission.reserve(
            "build",
            plan.request(&paths.generations_dir, &paths.root, workspace)?,
            fence,
        )?;
        ready
            .stage
            .preparation
            .observation
            .verify_current(db, fence)?;
        let inputs @ [cdna_copy, gtf_copy] = &ready.source_copies;
        let request = reference_request(spec, config, inputs);
        let digest = request.digest()?;
        db.set_job_request(&digest)?;
        let [tx2gene, gene_annotation] = build_annotation_tables(
            &result.gtf_path,
            &result.tx2gene_path,
            result.gene_annotation_path.as_ref().unwrap(),
            &plan.gtf,
            fence,
        )?;
        if plan.staging_bytes == 0 && !plan.stream_fasta {
            ready
                .generation
                .protect_payload_files([result.cdna_path.as_path()], fence)?;
            cdna_copy.require_current(
                fence,
                "reference FASTA copy changed before index construction",
            )?;
        }
        fence.poll()?;
        let build_report = build_native_index(result, plan, config, workspace, fence)?;
        fence.poll()?;
        plan.validate_outputs(result, &build_report)?;
        let payloads = result.payloads().context("reference annotation missing")?;
        ready
            .generation
            .protect_payload_files(payloads.map(|(_, path)| path), fence)?;
        let mapping = validate_index_mapping(result, &tx2gene, &plan.fasta, fence)?;
        let index = ManifestArtifact::snapshot_checked(
            ArtifactKind::ReferenceIndex.as_str(),
            &result.kallisto_index_path,
            fence,
        )?;
        let output_witnesses = vec![
            cdna_copy.clone(),
            gtf_copy.clone(),
            index,
            tx2gene,
            gene_annotation,
        ];
        let envelope = StageManifest::completed(
            "refs",
            spec.reference_id.clone(),
            std::mem::take(&mut ready.started),
        );
        let manifest = StageManifest {
            parameters: serde_json::to_value(ReferenceParameters {
                request: &request,
                request_sha256: &digest,
                transcript_source: &spec.transcript_source,
                gtf_source: &spec.gtf_source,
                checksum_catalog: &spec.checksum_catalog,
                mapping,
                index_threads: plan.threads,
                requested_index_threads: config.refs.index_threads,
                http_sources: [&cdna.http, &gtf.http],
                resource_execution: ReferenceExecution {
                    estimate: plan,
                    build_reservation: build_guard.snapshot(),
                    source_transfers: [&cdna.execution, &gtf.execution],
                    build_report: IndexBuildSummary {
                        transcripts: build_report.transcripts,
                        unitigs: build_report.unitigs,
                        kmers: build_report.kmers,
                        minimizers: build_report.minimizers,
                        edge_scratch_bytes: build_report.edge_scratch_bytes,
                    },
                },
            })?,
            tool_versions: BTreeMap::from([("kallistors".into(), crate::engines::KALLISTORS.into())]),
            input_artifacts: inputs.to_vec(),
            output_artifacts: output_witnesses,
            notes: vec!["Sources, annotation tables and index publish as one immutable reference generation.".into()],
            ..envelope
        };
        let output_witnesses = write_reference_manifest(
            result,
            manifest,
            plan.metadata_bytes,
            &ready.measurement,
            fence,
        )?;
        let control_bytes = retained_reference_bytes(ready, &request, &output_witnesses, fence)?;
        fence.check_now()?;
        fs::remove_dir(workspace)?;
        Ok(Step::Ready(ComputedReference {
            output_witnesses,
            request,
            digest,
            build_guard,
            control_bytes,
        }))
    }

    fn publish(
        owned: &OwnedStage<'_>,
        ready: ReferenceWork<'a>,
        computed: ComputedReference<'a>,
    ) -> Result<ReferenceBundle> {
        let OwnedStage {
            paths, db, fence, ..
        } = *owned;
        let ReferenceWork {
            stage,
            cdna,
            gtf,
            mut generation,
            result,
            admission,
            ..
        } = ready;
        let ReferenceStage {
            config,
            preparation,
            parent,
            parent_fence,
        } = stage;
        let expected = preparation.expected;
        let ComputedReference {
            output_witnesses,
            request,
            digest,
            build_guard,
            control_bytes,
        } = computed;
        let publication = crate::payload_publication::prepare(
            db,
            &mut generation,
            paths,
            &config.storage.shared_root,
            crate::payload_publication::Payload {
                outputs: &output_witnesses,
                resources: &admission,
                claims: vec![build_guard],
                control_bytes,
                source_verification_bytes: 0,
            },
            fence,
            &|_, _| {
                for input in [&cdna.input, &gtf.input] {
                    input.require_current(
                        fence,
                        "reference source changed during publication admission",
                    )?;
                }
                Ok(())
            },
        )?;
        // Drop the generation's work allowance before publication can release
        // the retained build memory.
        let mut generation = generation;
        let selection = publication.commit(
            lifecycle::Publication::new(
                &mut generation,
                &request,
                &[cdna.input.clone(), gtf.input.clone()],
            ),
            fence,
            |head| {
                let selection = ReferenceSelection::from_outputs(&result, head.clone(), config, &output_witnesses)?;
                preparation.observation.verify_current(&publication.db, fence)?;
                Ok(selection)
            },
            |db, selection| {
                preparation.observation.verify_catalog(db)?;
                parent_fence.check_now()?;
                publication.validate()?;
                db.select_reference(selection, expected)?;
                db.append_event(
                    "refs",
                    None,
                    "reference bundle prepared",
                    json!({"reference_id": result.id, "generation_id": selection.generation.generation_id, "request_sha256": digest}),
                )
            },
        )?;
        parent.cache_sealed_digests(&selection.generation, &output_witnesses);
        // Retain failed transfers for retry; successful generations own separate copies.
        for source in [cdna, gtf] {
            if let Err(error) = source.discard_transfer() {
                tracing::warn!("reference transfer cache cleanup failed: {error:#}");
            }
        }
        Ok(result)
    }
}

fn build_native_index(
    result: &ReferenceBundle,
    plan: &planning::Plan,
    config: &ProjectConfig,
    workspace: &Path,
    fence: &Fence<'_>,
) -> Result<kallistors::index::IndexBuildReport> {
    use rnaa_runtime::metrics::{Counted, Counter};
    use std::io::ErrorKind;

    let settings = IndexSettings::from_config(config);
    let staging = if plan.staging_bytes > 0 {
        Some(
            tempfile::Builder::new()
                .prefix("rnaa-reference-decoded-")
                .tempdir_in(workspace)?,
        )
    } else {
        None
    };
    let fasta_path = if let Some(directory) = &staging {
        let path = directory.path().join("transcriptome.fa");
        let output = Counted::new(fs::File::create_new(&path)?, Counter::TempBytesWritten);
        plan.write_decoded_fasta(&result.cdna_path, output, fence)?;
        path
    } else {
        result.cdna_path.clone()
    };
    let options = settings.options(plan.threads);
    let (fasta_path, reader, writer) = if plan.stream_fasta {
        let (reader, writer, path) = planning::fasta_pipe()?;
        (path, Some(reader), Some(writer))
    } else {
        (fasta_path, None, None)
    };
    std::thread::scope(|scope| {
        let worker = std::thread::Builder::new().spawn_scoped(scope, move || {
            // Keep the descriptor path open until the engine returns.
            let _reader = reader;
            kallistors::index::build_index_with_report(
                &result.kallisto_index_path,
                std::slice::from_ref(&fasta_path),
                options,
            )
        })?;
        let written = writer
            .map(|writer| plan.write_decoded_fasta(&result.cdna_path, writer, fence))
            .transpose();
        let built = worker
            .join()
            .map_err(|_| anyhow!("reference index thread panicked"))?
            .map_err(|err| anyhow!("kallistors index build failed: {err}"));
        if built.is_err()
            && written.as_ref().err().is_some_and(|error| {
                error
                    .downcast_ref::<std::io::Error>()
                    .is_some_and(|io| io.kind() == ErrorKind::BrokenPipe)
            })
        {
            return built;
        }
        written?;
        built
    })
}

fn write_reference_manifest(
    result: &ReferenceBundle,
    mut manifest: StageManifest,
    metadata_bytes: u64,
    measurement: &rnaa_runtime::metrics::Measurement,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    manifest.set_execution_metrics(measurement)?;
    let witness = ManifestArtifact::write_json_checked(
        ArtifactKind::Manifest.as_str(),
        &result.manifest_path,
        &manifest,
        Some(metadata_bytes),
        fence,
    )?;
    manifest.output_artifacts.push(witness);
    Ok(manifest.output_artifacts)
}

fn retained_reference_bytes(
    ready: &ReferenceWork<'_>,
    request: &StageRequest<ReferenceSettings<'_>>,
    output_witnesses: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<u64> {
    // The native build thread has joined, but its allocator can retain pages.
    // Carry the excess over the publication phase's fixed process allowance
    // into the existing control claim before releasing the build allowance.
    let resident = GenerationMetadataPlan::retained_process_memory(ready.plan.memory_bytes);
    let control = crate::payload_publication::control_bytes(
        &(
            request,
            output_witnesses,
            &ready.plan,
            &ready.result,
            &ready.cdna.input,
            &ready.cdna.http,
            &ready.cdna.execution,
            &ready.gtf.input,
            &ready.gtf.http,
            &ready.gtf.execution,
        ),
        4 * 1024 * 1024,
        fence,
    )?;
    control
        .checked_add(resident)
        .context("reference publication retained memory overflows")
}
