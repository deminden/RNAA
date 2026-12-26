//! Acquired-source planning, admitted native work and fenced publication.
use super::*;
use crate::http_transfer::TransferExecution;
use rnaa_storage::{
    Fence,
    generations::GenerationMetadataPlan,
    jobs::lifecycle::{self, OwnedStage, Stage, Step},
    resources::{ExecutionResources, ReservationSnapshot, ResourceReservation},
    shared_store::SharedStore,
};
use serde::Serialize;
use serde_json::Value;
use std::collections::BTreeMap;

#[derive(Serialize)]
struct ReferenceParameters<'a> {
    request: &'a StageRequest<ReferenceSettings<'a>>,
    request_sha256: &'a str,
    transcript_source: &'a source::SourceSpec,
    gtf_source: &'a source::SourceSpec,
    checksum_catalog: &'a Option<Value>,
    /// Absent for a custom reference, whose FASTA is used as it is.
    #[serde(skip_serializing_if = "Option::is_none")]
    annotated_transcripts: &'a Option<transcripts::AnnotatedTranscripts>,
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
    lease: &JobLease,
    preparation: &Preparation<'_>,
    stage: impl Stage<Output = ReferenceBundle>,
) -> Result<ReferenceBundle> {
    let db = lease.database();
    let child_fence = db.job_fence();
    let fence = Fence::join(preparation.parent_fence, &child_fence);
    fence.check_now()?;
    lifecycle::run_owned(
        &OwnedStage {
            paths,
            db: &db,
            attempt: lease.attempt_id(),
            fence: &fence,
        },
        stage,
    )
}

pub(super) struct ReferenceWork<'a> {
    preparation: &'a Preparation<'a>,
    started: String,
    measurement: rnaa_runtime::metrics::Measurement,
    admission: ExecutionResources,
    sources: [source::MaterializedSource; 2],
    annotated: Option<transcripts::AnnotatedTranscripts>,
    source_copies: [ManifestArtifact; 2],
    generation: Generation,
    result: ReferenceBundle,
    workspace: PathBuf,
    plan: planning::Plan,
}

pub(super) struct ComputedReference<'a> {
    pub output_witnesses: Vec<ManifestArtifact>,
    pub request: StageRequest<ReferenceSettings<'a>>,
    pub build_guard: ResourceReservation,
    pub control_bytes: u64,
}

impl<'a> Stage for &'a Preparation<'a> {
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
        // A competing producer may have committed between lookup and claim.
        if let Some(bundle) = reuse_reference(paths, db, self, fence)? {
            return Ok(Step::Complete(bundle));
        }
        let Preparation { spec, config, .. } = *self;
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
        let mut cdna = acquire(&spec.transcript_source, ArtifactKind::ReferenceCdna)?;
        let gtf = acquire(&spec.gtf_source, ArtifactKind::ReferenceGtf)?;
        let annotated = spec
            .transcripts
            .map(|_| {
                transcripts::keep_annotated(&mut cdna, &gtf.input, &config.refs, &admission, fence)
            })
            .transpose()?;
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
        let result = bundle_paths(&pinned, spec);
        let workspace = generation.head().payload_path.join(".rnaa_reference_work");
        fs::create_dir_all(&workspace)?;
        fs::create_dir_all(pinned.reference_dir(&spec.reference_id))?;
        drop(setup);
        let copies = [
            planning::SourceCopy {
                input: &cdna.input,
                path: &result.cdna_path,
            },
            planning::SourceCopy {
                input: &gtf.input,
                path: &result.gtf_path,
            },
        ];
        let plan = planning::Plan::inspect(copies, &config.refs, &admission, &workspace, fence)?;
        Ok(Step::Ready(ReferenceWork {
            preparation: self,
            started,
            measurement,
            admission,
            source_copies: copies.map(planning::SourceCopy::witness),
            sources: [cdna, gtf],
            annotated,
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
        let Preparation {
            spec,
            config,
            observation,
            ..
        } = ready.preparation;
        let (admission, plan, result, workspace) = (
            &ready.admission,
            &ready.plan,
            &ready.result,
            &ready.workspace,
        );
        let sources = ready.sources.each_ref();
        let build_guard = admission.reserve(
            "build",
            plan.request(&paths.generations_dir, &paths.root)?,
            fence,
        )?;
        observation.verify_current(db, fence)?;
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
        ready
            .generation
            .protect_payload_files([result.cdna_path.as_path()], fence)?;
        cdna_copy.require_current(
            fence,
            "reference FASTA copy changed before index construction",
        )?;
        fence.poll()?;
        let build_report = build_native_index(result, plan, config)?;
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
                annotated_transcripts: &ready.annotated,
                mapping,
                index_threads: plan.threads,
                requested_index_threads: config.refs.index_threads,
                http_sources: sources.map(|source| &source.http),
                resource_execution: ReferenceExecution {
                    estimate: plan,
                    build_reservation: build_guard.snapshot(),
                    source_transfers: sources.map(|source| &source.execution),
                    build_report: IndexBuildSummary {
                        transcripts: build_report.transcripts,
                        unitigs: build_report.unitigs,
                        kmers: build_report.kmers,
                        minimizers: build_report.minimizers,
                        edge_scratch_bytes: build_report.edge_scratch_bytes,
                    },
                },
            })?,
            tool_versions: BTreeMap::from([("kallistors".into(), rnaa_storage::engines::KALLISTORS.into())]),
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
            build_guard,
            control_bytes,
        }))
    }

    fn publish(
        owned: &OwnedStage<'_>,
        ready: ReferenceWork<'a>,
        computed: ComputedReference<'a>,
    ) -> Result<ReferenceBundle> {
        let ReferenceWork {
            preparation,
            sources,
            generation,
            result,
            admission,
            ..
        } = ready;
        let inputs = sources.each_ref().map(|source| source.input.clone());
        publish_reference(
            owned,
            preparation,
            inputs,
            (generation, &result, &admission),
            computed,
        )?;
        // Retain failed transfers for retry; successful generations own separate copies.
        for source in sources {
            if let Err(error) = source.discard_transfer() {
                tracing::warn!("reference transfer cache cleanup failed: {error:#}");
            }
        }
        Ok(result)
    }
}

/// Seal the files of a new or imported reference and select it.
pub(super) fn publish_reference(
    owned: &OwnedStage<'_>,
    preparation: &Preparation<'_>,
    inputs: [ManifestArtifact; 2],
    (mut generation, result, admission): (Generation, &ReferenceBundle, &ExecutionResources),
    computed: ComputedReference<'_>,
) -> Result<()> {
    let OwnedStage {
        paths, db, fence, ..
    } = *owned;
    let Preparation {
        config,
        expected,
        parent_fence,
        ..
    } = *preparation;
    let ComputedReference {
        output_witnesses,
        request,
        build_guard,
        control_bytes,
    } = computed;
    let shared = SharedStore::configured_root(&config.storage.shared_root, &paths.root).is_some();
    let publication = crate::payload_publication::prepare(
        db,
        &mut generation,
        paths,
        &config.storage.shared_root,
        crate::payload_publication::Payload {
            outputs: &output_witnesses,
            resources: admission,
            claims: vec![build_guard],
            control_bytes,
            source_verification_bytes: 0,
        },
        fence,
        &|bounded, _| {
            preparation.observation.verify_current(bounded, fence)?;
            // Local publication has no earlier shared writes. The seal
            // authenticates the sources immediately after admission.
            if shared {
                for input in &inputs {
                    input.require_current(
                        fence,
                        "reference source changed during publication admission",
                    )?;
                }
            }
            Ok(())
        },
    )?;
    // Release the generation's work claim before its retained control.
    let mut generation = generation;
    publication.commit(
            lifecycle::Publication::new(&mut generation, &request, &inputs),
            fence,
            |head| {
                let selection = ReferenceSelection::from_outputs(result, head.clone(), config, &output_witnesses)?;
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
                    json!({"reference_id": result.id, "generation_id": selection.generation.generation_id, "request_sha256": selection.generation.request_sha256}),
                )
            },
        )?;
    Ok(())
}

fn build_native_index(
    result: &ReferenceBundle,
    plan: &planning::Plan,
    config: &ProjectConfig,
) -> Result<kallistors::index::IndexBuildReport> {
    let options = IndexSettings::from_config(config).options(plan.threads);
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .spawn_scoped(scope, || {
                kallistors::index::build_index_with_report(
                    &result.kallisto_index_path,
                    std::slice::from_ref(&result.cdna_path),
                    options,
                )
            })?
            .join()
            .map_err(|_| anyhow!("reference index thread panicked"))?
            .map_err(|err| anyhow!("kallistors index build failed: {err}"))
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
    let [cdna, gtf] = &ready.sources;
    let control = crate::payload_publication::control_bytes(
        &(
            request,
            output_witnesses,
            &ready.plan,
            &ready.result,
            &cdna.input,
            &cdna.http,
            &cdna.execution,
            &gtf.input,
            &gtf.http,
            &gtf.execution,
        ),
        4 * 1024 * 1024,
        fence,
    )?;
    control
        .checked_add(resident)
        .context("reference publication retained memory overflows")
}
