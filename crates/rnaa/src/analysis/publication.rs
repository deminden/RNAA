//! Admission, revalidation and retained claims for DE and correlation publication.
use super::currency::AnalysisCurrency;
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, bail};
use rnaa_stages::analysis_request::{AnalysisRequest, FrozenAnalysisRequest};
use rnaa_storage::{
    ContrastSpec, Database, Fence, ManifestArtifact,
    cohorts::CohortSnapshot,
    error::Condition,
    generations::{
        Generation, GenerationMetadataPlan, OutputGroup, PayloadWitnesses, PublicationPayloadPlan,
    },
    jobs::lifecycle::Publication,
    model::StageOutput,
    resources::{ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SharedResultClaim, SuspendedSharedResult},
    state::ProjectStageState,
};
use serde::Serialize;
use serde_json::json;
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};

const MIB: u64 = 1024 * 1024;
// Leave working space for the inventory and catalog queries above the
// resident engine pages that the preceding stage still holds.
pub(super) const INSPECTION_MEMORY_BYTES: u64 =
    GenerationMetadataPlan::PROCESS_MEMORY_BYTES + 16 * MIB;

#[derive(Default)]
pub(super) struct Shared<'a> {
    pub root: Option<&'a Path>,
    pub view_paths: &'a [PathBuf],
    pub producer_files: &'a [ManifestArtifact],
    pub source: Option<SuspendedSharedResult>,
    /// Resident working memory above the fixed process allowance.
    pub retained_memory_bytes: u64,
}

pub(super) struct Admitted {
    pub db: Database,
    pub work: Arc<ResourceReservation>,
    pub max_json_bytes: u64,
    source: Option<SharedResult>,
    pub views: Option<super::views::Plan>,
}

pub(super) struct Outputs<'a> {
    pub artifacts: Vec<StageOutput>,
    pub witnesses: BTreeMap<PathBuf, ManifestArtifact>,
    pub descriptor: PathBuf,
    pub view_paths: &'a [PathBuf],
    pub claim: Option<&'a SharedResultClaim>,
    pub contributing_runs: usize,
    pub contrasts: Option<&'a [ContrastSpec]>,
}

impl Admitted {
    pub fn commit<P: Serialize>(
        &self,
        generation: &mut Generation,
        request: &AnalysisRequest<P>,
        Outputs {
            mut artifacts,
            mut witnesses,
            descriptor,
            view_paths,
            claim,
            contributing_runs,
            contrasts,
        }: Outputs<'_>,
        currency: &AnalysisCurrency,
        fence: &Fence<'_>,
    ) -> Result<u64> {
        let witness = request.write_descriptor(&descriptor, Some(self.max_json_bytes), fence)?;
        witnesses.insert(descriptor.clone(), witness);
        artifacts.push((rnaa_storage::ArtifactKind::Manifest, descriptor));
        let mut records =
            super::prepare_analysis_artifacts(&self.db, &artifacts, &witnesses, fence)?;
        let views = self
            .views
            .as_ref()
            .zip(claim)
            .map(|(plan, claim)| {
                super::views::prepare(
                    plan,
                    view_paths,
                    &self.db,
                    claim.store(),
                    &self.work,
                    &mut records,
                    fence,
                )
            })
            .transpose()?;
        let recorded = records.len() as u64;
        currency.verify_current(&self.db, request, fence)?;
        Publication::new(generation, &request.request, &request.inputs).commit(
            &records,
            fence,
            |head| {
                if let Some(source) = &self.source {
                    source.verify_current(fence)?;
                }
                if let Some(claim) = claim {
                    claim.prepare(&self.db, head)?;
                }
                Ok(())
            },
            |db, ()| {
                currency.publish_settings(db, request)?;
                if let Some(contrasts) = contrasts {
                    db.replace_contrasts(contrasts)?;
                }
                let stage = request.request.stage.as_str();
                db.set_project_stage_state(stage, ProjectStageState::Done, None)?;
                db.append_event(
                    stage,
                    None,
                    if stage == "corr" {
                        super::CORR_EVENTS[1]
                    } else {
                        super::DE_EVENTS[1]
                    },
                    json!({ "outputs_recorded": recorded, "contributing_runs": contributing_runs }),
                )
            },
        )?;
        if let Some(views) = views {
            views.finish()?;
        }
        Ok(recorded)
    }
}

#[derive(PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    views: Option<super::views::Plan>,
}

impl Plan {
    fn capture(
        ctx: StageCtx<'_>,
        generation: &Generation,
        descriptor_bytes: u64,
        correlation: bool,
        shared: &Shared<'_>,
        cohort: &CohortSnapshot,
        witnesses: PayloadWitnesses<'_>,
    ) -> Result<Self> {
        let StageCtx {
            project: ProjectCtx { db, paths, .. },
            fence,
            ..
        } = ctx;
        let payload = generation.publication_payload_plan(witnesses, fence)?;
        let manifest_bytes = if correlation {
            // The main manifest is updated here. Module metadata is already final.
            fs::metadata(paths.manifest_path("corr", db.project_id()))?.len()
        } else {
            // DE seals its manifest under fitting or shared-copy admission.
            // Publication verifies those bytes through the payload inventory.
            0
        };
        // The typed request has its own allowance. Its descriptor is streamed,
        // with space here for the catalog's serialized request and copies.
        let streamed = descriptor_bytes
            .checked_mul(4)
            .context("publication request encoding estimate overflow")?;
        let mut metadata = db
            .analysis_publication_metadata_plan(cohort)?
            .with_publication_documents(payload.catalog_metadata_bytes(manifest_bytes)?, streamed)?
            .with_config_file(&paths.config_path)?;
        metadata.limits.max_tree_entries = metadata.limits.max_tree_entries.max(4096);
        let views = shared
            .root
            .map(|_| super::views::Plan::capture(shared.view_paths, shared.producer_files, fence))
            .transpose()?;
        Ok(Self {
            metadata,
            payload,
            views,
        })
    }

    fn request(
        &self,
        root: &Path,
        shared_root: Option<&Path>,
        request_memory: u64,
    ) -> Result<ResourceRequest> {
        let shared = shared_root.zip(self.views.as_ref().map(|views| views.budget));
        let working_memory = request_memory
            .checked_add(16 * MIB * u64::from(shared.is_some()))
            .context("publication working memory overflow")?;
        self.metadata
            .publication_request(root, shared, working_memory)
    }
}

pub(super) fn admit<P>(
    ctx: StageCtx<'_>,
    generation: &mut Generation,
    frozen: &FrozenAnalysisRequest<P>,
    cohort: &CohortSnapshot,
    mut shared: Shared<'_>,
) -> Result<Admitted> {
    let StageCtx {
        project: ProjectCtx { paths, db, .. },
        resources,
        fence,
    } = ctx;
    let correlation = match generation.head().output_group {
        OutputGroup::De => false,
        OutputGroup::Corr => true,
        _ => bail!("analysis publication requires a DE or correlation generation"),
    };
    let (inspect_phase, work_phase, source_phase, model) = if correlation {
        (
            "publication-inspect",
            "publish",
            "shared-corr.source",
            "correlation-publication-v2",
        )
    } else {
        (
            "publication.inspect",
            "publication",
            "shared-de.source",
            "de-publication-v1",
        )
    };
    let source = shared.source.take();
    let stage = generation.head().stage.clone();
    let capture = |generation: &Generation, witnesses| {
        Plan::capture(
            ctx,
            generation,
            frozen.descriptor_bytes(),
            correlation,
            &shared,
            cohort,
            witnesses,
        )
    };
    let inspection = resources.reserve(
        inspect_phase,
        ResourceRequest::compute(
            1,
            INSPECTION_MEMORY_BYTES
                .checked_add(shared.retained_memory_bytes)
                .context("analysis publication inspection memory overflow")?,
        ),
        fence,
    )?;
    // Size known payloads from the producer receipts. Authenticate them
    // after the final capacity wait and before preparing shared views.
    let plan = capture(
        generation,
        PayloadWitnesses::Estimate(shared.producer_files),
    )?;
    let request_memory = frozen.decoded_memory_bytes();
    let working_memory = request_memory
        .checked_add(shared.retained_memory_bytes)
        .context("analysis publication working memory overflow")?;
    let request = plan.request(&paths.root, shared.root, working_memory)?;
    let correlation_details = correlation.then(|| {
        json!({"model": model,
        "memory_bytes": request.memory_bytes, "request_memory_bytes": request_memory,
        "output_bytes": request.disks[0].bytes})
    });
    let details = correlation_details
        .clone()
        .unwrap_or_else(|| json!({"model": model, "request": request}));
    db.append_event(&stage, None, "publication resources planned", details)?;
    drop(inspection);

    // The work claim and suspended foreign metadata must be admitted together.
    let (work, source) = if let Some(token) = source {
        let (source, work) =
            token.resume_with_work(resources, source_phase, (work_phase, request), fence, None)?;
        (work, Some(source))
    } else {
        (resources.reserve(work_phase, request, fence)?, None)
    };
    if capture(generation, PayloadWitnesses::Verify(shared.producer_files))? != plan {
        return Err(Condition::InputChanged.with_message(format_args!(
            "{stage} publication inputs or metadata changed after admission; retry"
        )));
    }
    let work = Arc::new(work);
    let db = generation.admit_publication(work.clone(), plan.metadata.limits)?;
    let max_json_bytes = plan.metadata.limits.max_json_bytes;
    let details = if let Some(mut details) = correlation_details {
        details["max_json_bytes"] = max_json_bytes.into();
        details
    } else {
        json!({"model": model, "reservation": work.snapshot()})
    };
    db.append_event(&stage, None, "publication resources admitted", details)?;
    Ok(Admitted {
        db,
        work,
        max_json_bytes,
        source,
        views: plan.views,
    })
}

#[cfg(test)]
mod de_tests;
