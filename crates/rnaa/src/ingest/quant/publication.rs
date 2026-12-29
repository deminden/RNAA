//! One final allowance covers views, source checks, sealing and registration.
use super::*;
use crate::context::StageCtx;
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_storage::{
    error::{Condition, tag},
    generations::{
        GenerationInspectionLimits, GenerationMetadataPlan, PayloadWitnesses,
        PublicationPayloadPlan,
    },
    resources::ResourceRequest,
    shared_store::{SharedResult, SuspendedSharedResult, ViewBudget},
};
use std::{sync::Arc, time::Instant};

#[derive(Debug, PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    views: Option<(PathBuf, ViewBudget)>,
    configuration: (String, String),
}
impl Plan {
    fn capture(
        db: &Database,
        generation: &Generation,
        outputs: &[ManifestArtifact],
        config: &ProjectConfig,
        configuration_limits: GenerationInspectionLimits,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let root = db.path().parent().context("project has no root")?;
        // Hash bounded catalog configuration before collecting the payload, so
        // their decoded allocations never overlap in the inspection allowance.
        let catalog_config = db.with_inspection_limits(configuration_limits)?.project()?;
        let catalog_sha256 = hex::encode(Sha256::digest(catalog_config.config_json.as_bytes()));
        drop(catalog_config);
        let config_file = rnaa_storage::ManifestArtifact::snapshot_checked(
            "CONFIGURATION",
            &root.join("rnaa.toml"),
            fence,
        )?;
        let payload =
            generation.publication_payload_plan(PayloadWitnesses::Estimate(outputs), fence)?;
        let [abundance, _, manifest, ..] = outputs else {
            bail!("incomplete quantification outputs");
        };
        let views = crate::storage::resolve_shared_root(config, root)
            .map(|path| {
                Ok::<_, anyhow::Error>((path, ViewBudget::estimate([abundance], 0, fence)?))
            })
            .transpose()?;
        let metadata = db
            .run_publication_metadata_plan(&generation.head().subject)?
            .with_additional_metadata(payload.catalog_metadata_bytes(manifest.bytes)?)?
            .with_config_file(&root.join("rnaa.toml"))?;
        Ok(Self {
            metadata,
            payload,
            views,
            configuration: (catalog_sha256, config_file.checksum),
        })
    }
    fn same_inputs(&self, current: &Self) -> bool {
        self.payload == current.payload
            && self.views == current.views
            && self.configuration == current.configuration
    }
    fn covers(&self, current: &Self) -> bool {
        let admitted = self.metadata.limits;
        let needed = current.metadata.limits;
        self.metadata.memory_bytes >= current.metadata.memory_bytes
            && admitted.max_json_bytes >= needed.max_json_bytes
            && admitted.max_catalog_rows >= needed.max_catalog_rows
            && admitted.max_tree_entries >= needed.max_tree_entries
            && admitted.max_tree_depth >= needed.max_tree_depth
            && admitted.config_file_bytes == needed.config_file_bytes
    }
    fn request(
        &self,
        db: &Database,
        source: &super::super::source::Source,
        inspection_memory: u64,
    ) -> Result<ResourceRequest> {
        let verification = source.verification_request();
        let shared = self
            .views
            .as_ref()
            .map(|(path, budget)| (path.as_path(), *budget));
        let mut metadata = self.metadata;
        metadata.memory_bytes = metadata.memory_bytes.max(inspection_memory);
        let root = db.path().parent().context("project has no root")?;
        let mut request = metadata.publication_request(root, shared, verification.memory_bytes)?;
        request.cpu_threads = verification.cpu_threads.max(1);
        Ok(request)
    }
}

pub(super) struct Admitted {
    pub db: Database,
    pub work: Arc<ResourceReservation>,
    pub foreign: Option<SharedResult>,
}

/// What one quantification publishes: its artifacts, the input source they
/// came from and the index group whose resources it shares.
pub(super) struct Published<'a> {
    pub outputs: &'a [ManifestArtifact],
    pub source: &'a super::super::source::Source,
    pub index_group: &'a QuantIndexGroup,
}

pub(super) fn admit(
    ctx: StageCtx<'_>,
    generation: &mut Generation,
    published: Published<'_>,
    foreign: Option<SuspendedSharedResult>,
) -> Result<Admitted> {
    let StageCtx {
        project: ProjectCtx { db, config, .. },
        resources,
        fence,
    } = ctx;
    let Published {
        source,
        index_group,
        outputs,
    } = published;
    // Initial configuration hashing reads only the project row. The full
    // publication plan sizes the rest of the catalog after inspection admission.
    let configuration = db.project_record_metadata_plan()?;
    let inspection_memory = configuration.memory_bytes;
    let resident_bytes = foreign
        .as_ref()
        .map_or(0, |_| index_group.resident_overhead());
    let inspection_claim = inspection_memory
        .checked_add(resident_bytes)
        .context("count publication inspection memory overflow")?;
    let reserve = |phase, request| {
        resources
            .reserve_bundle_with_wait(vec![(phase, request)], fence, &|wait| {
                index_group.relieve_idle_pressure(resources, wait)
            })?
            .pop()
            .context("count publication claim missing")
    };
    let inspection = reserve(
        "publication.inspect",
        ResourceRequest::compute(1, inspection_claim),
    )?;
    let capture = || Plan::capture(db, generation, outputs, config, configuration.limits, fence);
    // Compare publication geometry here. The producer witnesses are
    // authenticated after admission, before preparing any shared view.
    let mut plan = capture()?;
    let mut request = plan.request(db, source, inspection_memory)?;
    db.append_event(
        "quant",
        Some(&generation.head().subject),
        "publication resources planned",
        serde_json::json!({"model":"quant-publication-v1", "request":request}),
    )?;
    drop(inspection);
    let mut foreign = foreign;
    let started = Instant::now();
    let (work, foreign) = loop {
        let (work, resumed) = if let Some(token) = foreign.take() {
            let (source, work) =
                reserve_shared(ctx, index_group, "publication", request.clone(), token)?;
            (work, Some(source))
        } else {
            (reserve("publication", request.clone())?, None)
        };
        let current = capture()?;
        if !plan.same_inputs(&current) {
            return Err(tag(
                anyhow::anyhow!(
                    "count publication inputs or metadata plan changed during admission; retry"
                ),
                Condition::InputChanged,
            ));
        }
        if plan.covers(&current) {
            break (work, resumed);
        }
        // Foreign producer documents or the target run's catalog can grow during
        // the wait. Release foreign proof and CPU before admitting the larger bundle.
        plan = current;
        request = plan.request(db, source, inspection_memory)?;
        db.append_event(
            "quant",
            Some(&generation.head().subject),
            "publication resources replanned",
            serde_json::json!({"model":"quant-publication-v1", "request":request}),
        )?;
        foreign = resumed.map(|source| source.suspend(fence)).transpose()?;
        drop(work);
        fence.poll()?;
        if started.elapsed() >= resources.timeout() {
            bail!("count publication catalog kept growing during resource admission; retry");
        }
    };
    let work = Arc::new(work);
    let bounded = generation.admit_publication(work.clone(), plan.metadata.limits)?;
    bounded.append_event(
        "quant",
        Some(&generation.head().subject),
        "publication resources admitted",
        serde_json::json!({"model":"quant-publication-v1", "reservation":work.snapshot()}),
    )?;
    Ok(Admitted {
        db: bounded,
        work,
        foreign,
    })
}

/// Admit source inspection and its consumer together before decoding the proof.
pub(super) fn reserve_shared(
    ctx: StageCtx<'_>,
    index_group: &QuantIndexGroup,
    phase: &str,
    mut request: ResourceRequest,
    source: SuspendedSharedResult,
) -> Result<(SharedResult, ResourceReservation)> {
    let StageCtx {
        resources, fence, ..
    } = ctx;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(index_group.resident_overhead())
        .context("shared count reuse memory overflow")?;
    source.resume_with_work(
        resources,
        "shared_result.source",
        (phase, request),
        fence,
        Some(&|wait| index_group.relieve_idle_pressure(resources, wait)),
    )
}

/// Authenticate the exact files and keep the lineage the producer wrote.
pub(super) fn verify_producer(
    generation: &Generation,
    produced: &ProducedQuant,
    reference: &ReferenceSelection,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    for file in &produced.outputs {
        verify_output(file, fence)?;
    }
    generation.protect_payload_files([produced.artifacts.manifest_path.as_path()], fence)?;
    let mut input_artifacts = produced.input_artifacts().to_vec();
    input_artifacts.push(reference.index.clone());
    Ok(input_artifacts)
}

pub(super) fn verify_output(file: &ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
    file.require_current(
        fence,
        format_args!(
            "quantification output differs from its recorded digest: {}",
            file.path
        ),
    )
}

#[cfg(test)]
mod tests;
