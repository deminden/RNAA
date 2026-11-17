//! Release fitting/source claims before admitting complete final DE publication.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectPaths,
    generations::{Generation, GenerationMetadataPlan, PublicationPayloadPlan},
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SharedStore, SuspendedSharedResult},
};
use rnaa_stages::analysis_request::{DeOptions, FrozenAnalysisRequest};
use std::{path::PathBuf, sync::Arc};

#[derive(Debug, PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    views: Option<super::views::Plan>,
    local_bytes: u64,
}
impl Plan {
    fn capture(
        db: &Database,
        generation: &Generation,
        paths: &ProjectPaths,
        descriptor_bytes: u64,
        view_paths: &[PathBuf],
        shared: bool,
    ) -> Result<Self> {
        let payload = generation.publication_payload_plan()?;
        let manifest = std::fs::metadata(
            paths
                .de_project_dir(db.project_id())
                .join("deseq2_manifest.json"),
        )?
        .len();
        let new_metadata = payload
            .encoded_bytes
            .checked_mul(4)
            .and_then(|n| n.checked_add(descriptor_bytes.checked_mul(4)?))
            .and_then(|n| n.checked_add(manifest.checked_mul(4)?))
            .and_then(|n| n.checked_add(64 * 1024))
            .context("DE publication metadata estimate overflow")?;
        let mut metadata = db
            .publication_metadata_plan()?
            .with_additional_metadata(new_metadata)?
            .with_config_file(&paths.config_path)?;
        metadata.limits.max_tree_entries = metadata.limits.max_tree_entries.max(4096);
        let views = shared
            .then(|| super::views::Plan::capture(view_paths, db))
            .transpose()?;
        let local_bytes = metadata
            .limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .and_then(|n| n.checked_add(views.as_ref().map_or(0, |v| v.local_bytes)))
            .context("DE publication disk estimate overflow")?;
        Ok(Self {
            metadata,
            payload,
            views,
            local_bytes,
        })
    }
}

pub(super) struct Admitted {
    pub db: Database,
    pub work: Arc<ResourceReservation>,
    pub max_json_bytes: u64,
    pub source: Option<SharedResult>,
    pub views: Option<super::views::Plan>,
}
/// The shared store, when configured, and the suspended foreign result this
/// generation was copied from, if any.
pub(super) struct Shared<'a> {
    pub store: Option<&'a SharedStore>,
    pub source: Option<SuspendedSharedResult>,
}

pub(super) fn admit(
    db: &Database,
    resources: &ExecutionResources,
    generation: &mut Generation,
    paths: &ProjectPaths,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    view_paths: &[PathBuf],
    shared: Shared<'_>,
) -> Result<Admitted> {
    let Shared { store, source } = shared;
    let inspection = resources.reserve(
        "publication.inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![],
        },
        &|| db.check_job(),
    )?;
    let plan = Plan::capture(
        db,
        generation,
        paths,
        frozen.descriptor_bytes(),
        view_paths,
        store.is_some(),
    )?;
    let memory_bytes = plan
        .metadata
        .memory_bytes
        .checked_add(frozen.memory_bytes())
        .and_then(|n| n.checked_add(plan.views.as_ref().map_or(0, |v| v.memory_bytes)))
        .and_then(|n| n.checked_add(if store.is_some() { 16 * 1024 * 1024 } else { 0 }))
        .context("DE publication memory estimate overflow")?;
    let mut disks = vec![DiskRequest {
        path: paths.root.clone(),
        bytes: plan.local_bytes,
    }];
    if let Some(store) = store {
        disks.push(DiskRequest {
            path: store.root().into(),
            bytes: plan
                .views
                .as_ref()
                .context("DE views plan missing")?
                .shared_bytes,
        });
    }
    let request = ResourceRequest {
        cpu_threads: 1,
        memory_bytes,
        disks,
    };
    db.append_event(
        &generation.head().stage,
        None,
        "publication resources planned",
        serde_json::json!({"model":"de-publication-v1","request":request}),
    )?;
    drop(inspection);
    let (work, source) = if let Some(token) = source {
        let mut claims = resources
            .reserve_bundle(
                vec![
                    ("shared-de.source", token.metadata_request()),
                    ("publication", request),
                ],
                &|| db.check_job(),
            )?
            .into_iter();
        let source = token.resume(
            claims
                .next()
                .context("DE publication source claim missing")?,
        )?;
        (
            claims.next().context("DE publication claim missing")?,
            Some(source),
        )
    } else {
        (
            resources.reserve("publication", request, &|| db.check_job())?,
            None,
        )
    };
    if Plan::capture(
        db,
        generation,
        paths,
        frozen.descriptor_bytes(),
        view_paths,
        store.is_some(),
    )? != plan
    {
        bail!("DE publication inputs or metadata changed after admission; retry");
    }
    let work = Arc::new(work);
    let bounded = generation.admit_publication(work.clone(), plan.metadata.limits)?;
    bounded.append_event(
        &generation.head().stage,
        None,
        "publication resources admitted",
        serde_json::json!({"model":"de-publication-v1","reservation":work.snapshot()}),
    )?;
    Ok(Admitted {
        db: bounded,
        work,
        max_json_bytes: plan.metadata.limits.max_json_bytes,
        source,
        views: plan.views,
    })
}

#[cfg(test)]
mod tests;
