//! Admit final correlation witnesses, metadata and catalog validation together.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectPaths,
    generations::{Generation, GenerationMetadataPlan, PublicationPayloadPlan},
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::analysis_request::FrozenCorrelationRequest;
#[cfg(test)]
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions};

#[derive(Debug, Clone, PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    output_bytes: u64,
}
impl Plan {
    fn capture(
        db: &Database,
        generation: &Generation,
        paths: &ProjectPaths,
        descriptor: u64,
    ) -> Result<Self> {
        let payload = generation.publication_payload_plan()?;
        let manifest_bytes = std::fs::metadata(paths.manifest_path("corr", db.project_id()))?.len();
        // Input witnesses can also appear in producer edges. Include their
        // repeated encoding, path inventories, the base manifest and new request.
        let new_metadata = payload
            .encoded_bytes
            .checked_mul(4)
            .and_then(|n| descriptor.checked_mul(4).and_then(|d| n.checked_add(d)))
            .and_then(|n| n.checked_add(manifest_bytes))
            .and_then(|n| n.checked_add(64 * 1024))
            .context("correlation publication metadata estimate overflow")?;
        let mut metadata = db
            .publication_metadata_plan()?
            .with_additional_metadata(new_metadata)?
            .with_config_file(&paths.root.join("rnaa.toml"))?;
        // The newly produced correlation tree must also fit the fixed inspection
        // envelope; producer verification retains its independently sized limits.
        metadata.limits.max_tree_entries = metadata.limits.max_tree_entries.max(4096);
        // Three file documents plus compact catalog copies, indexes and SQLite
        // page/WAL overhead. This is a conservative future-write estimate, not a
        // hard cap on SQLite's allocator or unrelated writers/checkpoint work.
        let output_bytes = metadata
            .limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .context("correlation publication disk estimate overflow")?;
        Ok(Self {
            metadata,
            payload,
            output_bytes,
        })
    }
}

#[derive(Default)]
pub(super) struct Shared<'a> {
    pub root: Option<&'a std::path::Path>,
    pub retained_memory: u64,
    pub source: Option<rnaa_core::shared_store::SuspendedSharedResult>,
}
pub(super) struct AdmittedPublication {
    pub db: Database,
    pub max_json_bytes: u64,
    pub source: Option<rnaa_core::shared_store::SharedResult>,
}

#[cfg(test)]
pub(super) fn admit(
    resources: &ExecutionResources,
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    request: &AnalysisRequest<CorrOptions>,
) -> Result<AdmittedPublication> {
    admit_request(
        resources,
        db,
        generation,
        paths,
        request.publication_metadata_bytes(&|| db.check_job())?,
        0,
        Shared::default(),
    )
}

pub(super) fn admit_frozen(
    resources: &ExecutionResources,
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    request: &FrozenCorrelationRequest,
    shared: Shared<'_>,
) -> Result<AdmittedPublication> {
    admit_request(
        resources,
        db,
        generation,
        paths,
        request.descriptor_bytes(),
        request.memory_bytes(),
        shared,
    )
}

fn admit_request(
    resources: &ExecutionResources,
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    descriptor: u64,
    request_memory: u64,
    shared: Shared<'_>,
) -> Result<AdmittedPublication> {
    if shared.retained_memory > 0
        && shared
            .retained_memory
            .checked_add(64 * 1024 * 1024)
            .is_none_or(|n| n > resources.limits().memory_bytes)
    {
        bail!("shared source and correlation publication inspection exceed available memory");
    }
    let inspection = resources.reserve(
        "publication-inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![],
        },
        &|| db.check_job(),
    )?;
    let plan = Plan::capture(db, generation, paths, descriptor)?;
    let memory = plan
        .metadata
        .memory_bytes
        .checked_add(request_memory)
        .and_then(|n| {
            n.checked_add(if shared.root.is_some() {
                16 * 1024 * 1024
            } else {
                0
            })
        })
        .context("publication request memory overflow")?;
    if shared.retained_memory > 0
        && memory
            .checked_add(shared.retained_memory)
            .is_none_or(|n| n > resources.limits().memory_bytes)
    {
        bail!("shared source and correlation publication exceed available memory");
    }
    db.append_event(
        "corr",
        None,
        "publication resources planned",
        serde_json::json!({
            "model":"correlation-publication-v1", "memory_bytes":memory,
            "request_memory_bytes":request_memory,
            "output_bytes":plan.output_bytes,
        }),
    )?;
    drop(inspection);
    let request = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: memory,
        // Payloads remain independent local files. Shared discovery has its
        // own future SQLite/index disk allowance before the project commit.
        disks: {
            let mut disks = vec![DiskRequest {
                path: paths.root.clone(),
                bytes: plan.output_bytes,
            }];
            if let Some(root) = shared.root {
                disks.push(DiskRequest {
                    path: root.into(),
                    bytes: 16 * 1024 * 1024,
                });
            }
            disks
        },
    };
    let (reservation, source) = if let Some(token) = shared.source {
        let mut claims = resources
            .reserve_bundle(
                vec![
                    ("shared-corr.source", token.metadata_request()),
                    ("publish", request),
                ],
                &|| db.check_job(),
            )
            .context("correlation publication admission failed")?
            .into_iter();
        let source = token.resume(
            claims
                .next()
                .context("shared correlation metadata claim missing")?,
        )?;
        (
            claims
                .next()
                .context("correlation publication claim missing")?,
            Some(source),
        )
    } else {
        (
            resources
                .reserve("publish", request, &|| db.check_job())
                .context("correlation publication admission failed")?,
            None,
        )
    };
    if Plan::capture(db, generation, paths, descriptor)? != plan {
        bail!("correlation publication inputs or metadata plan changed after shared admission");
    }
    let bounded = generation.admit_publication(reservation, plan.metadata.limits)?;
    bounded.append_event(
        "corr",
        None,
        "publication resources admitted",
        serde_json::json!({
            "model":"correlation-publication-v1", "memory_bytes":memory,
            "request_memory_bytes":request_memory,
            "output_bytes":plan.output_bytes, "max_json_bytes":plan.metadata.limits.max_json_bytes,
        }),
    )?;
    Ok(AdmittedPublication {
        db: bounded,
        max_json_bytes: plan.metadata.limits.max_json_bytes,
        source,
    })
}

#[cfg(test)]
mod tests;
