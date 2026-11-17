//! One final allowance covers views, source checks, sealing and registration.
use super::*;
use rnaa_core::{
    generations::{GenerationInspectionLimits, GenerationMetadataPlan, PublicationPayloadPlan},
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SuspendedSharedResult, VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES},
};
use sha2::{Digest, Sha256};
use std::{sync::Arc, time::Instant};

#[derive(Debug, PartialEq, Eq)]
struct Plan {
    metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    abundance_bytes: u64,
    local_bytes: u64,
    shared_root: Option<PathBuf>,
    configuration: (String, String),
}
impl Plan {
    fn capture(
        db: &Database,
        generation: &Generation,
        artifacts: &QuantArtifacts,
        config: &ProjectConfig,
        configuration_limits: GenerationInspectionLimits,
    ) -> Result<Self> {
        let root = db.path().parent().context("project has no root")?;
        // Hash bounded catalog configuration before collecting the payload, so
        // their decoded allocations never overlap in the inspection allowance.
        let catalog_config = db.with_inspection_limits(configuration_limits)?.project()?;
        let catalog_sha256 = hex::encode(Sha256::digest(catalog_config.config_json.as_bytes()));
        drop(catalog_config);
        let config_file = rnaa_core::ManifestArtifact::snapshot_checked(
            "CONFIGURATION",
            &root.join("rnaa.toml"),
            || db.check_job(),
        )?;
        let payload = generation.publication_payload_plan()?;
        let shared_root = crate::storage::resolve_shared_root(config, root);
        let manifest_bytes = fs::metadata(&artifacts.manifest_path)?.len();
        let abundance_bytes = fs::metadata(&artifacts.abundance_h5)?.len();
        let new_metadata = payload
            .encoded_bytes
            .checked_mul(4)
            .and_then(|n| manifest_bytes.checked_mul(4).and_then(|m| n.checked_add(m)))
            .and_then(|n| n.checked_add(64 * 1024))
            .context("count publication metadata estimate overflow")?;
        let metadata = db
            .publication_metadata_plan()?
            .with_additional_metadata(new_metadata)?
            .with_config_file(&root.join("rnaa.toml"))?;
        // Include document/catalog copies and SQLite page/WAL overhead. This
        // promises future writes, not a hard cap on SQLite or foreign writers.
        let local_bytes = metadata
            .limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .and_then(|n| {
                n.checked_add(if shared_root.is_some() {
                    abundance_bytes.checked_add(VIEW_STAGING_BYTES)?
                } else {
                    0
                })
            })
            .context("count publication disk estimate overflow")?;
        Ok(Self {
            metadata,
            payload,
            abundance_bytes,
            local_bytes,
            shared_root,
            configuration: (catalog_sha256, config_file.checksum),
        })
    }
    fn same_inputs(&self, current: &Self) -> bool {
        self.payload == current.payload
            && self.abundance_bytes == current.abundance_bytes
            && self.shared_root == current.shared_root
            && self.configuration == current.configuration
    }
    fn covers(&self, current: &Self) -> bool {
        let admitted = self.metadata.limits;
        let needed = current.metadata.limits;
        self.metadata.memory_bytes >= current.metadata.memory_bytes
            && self.local_bytes >= current.local_bytes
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
        let mut disks = vec![DiskRequest {
            path: db.path().parent().context("project has no root")?.into(),
            bytes: self.local_bytes,
        }];
        if let Some(root) = &self.shared_root {
            disks.push(DiskRequest {
                path: root.clone(),
                bytes: self
                    .abundance_bytes
                    .checked_add(16 * 1024 * 1024)
                    .context("count shared publication disk estimate overflow")?,
            });
        }
        Ok(ResourceRequest {
            cpu_threads: verification.cpu_threads.max(1),
            memory_bytes: self
                .metadata
                .memory_bytes
                .max(inspection_memory)
                .checked_add(VIEW_MEMORY_BYTES)
                .and_then(|n| n.checked_add(verification.memory_bytes))
                .context("count publication memory estimate overflow")?,
            disks,
        })
    }
}

pub(super) struct Admitted {
    pub db: Database,
    pub max_json_bytes: u64,
    pub work: Arc<ResourceReservation>,
    pub foreign: Option<SharedResult>,
}

/// What one quantification publishes: its artifacts, the input source they
/// came from and the index group whose resources it shares.
pub(super) struct Published<'a> {
    pub artifacts: &'a QuantArtifacts,
    pub source: &'a super::super::source::Source,
    pub index_group: &'a QuantIndexGroup,
}

pub(super) fn admit(
    db: &Database,
    resources: &ExecutionResources,
    generation: &mut Generation,
    config: &ProjectConfig,
    published: Published<'_>,
    foreign: Option<SuspendedSharedResult>,
) -> Result<Admitted> {
    let Published {
        artifacts,
        source,
        index_group,
    } = published;
    // Only scalar catalog lengths are retained before admission. The measured
    // bound also covers hashing configuration without an unbounded JSON copy.
    let configuration_limits = db.publication_metadata_plan()?.limits;
    let inspection_memory = configuration_limits
        .max_json_bytes
        .checked_mul(2)
        .and_then(|n| n.checked_add(128 * 1024))
        .context("count configuration inspection estimate overflow")?
        .max(64 * 1024 * 1024);
    let inspection = reserve(
        db,
        resources,
        index_group,
        vec![(
            "publication.inspect",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: inspection_memory,
                disks: vec![],
            },
        )],
    )?;
    let mut plan = Plan::capture(db, generation, artifacts, config, configuration_limits)?;
    let mut request = plan.request(db, source, inspection_memory)?;
    db.append_event(
        "quant",
        Some(&artifacts.run_accession),
        "publication resources planned",
        serde_json::json!({"model":"quant-publication-v1", "request":request}),
    )?;
    drop(inspection);
    let mut foreign = foreign;
    let started = Instant::now();
    let (work, foreign) = loop {
        let (work, resumed) = if let Some(token) = foreign.take() {
            let mut guards = reserve(
                db,
                resources,
                index_group,
                vec![
                    ("shared_result.source", token.metadata_request()),
                    ("publication", request.clone()),
                ],
            )?
            .into_iter();
            let foreign =
                token.resume(guards.next().context("count foreign proof claim missing")?)?;
            (
                guards.next().context("count publication claim missing")?,
                Some(foreign),
            )
        } else {
            (
                reserve(
                    db,
                    resources,
                    index_group,
                    vec![("publication", request.clone())],
                )?
                .pop()
                .context("count publication claim missing")?,
                None,
            )
        };
        let current = Plan::capture(db, generation, artifacts, config, configuration_limits)?;
        if !plan.same_inputs(&current) {
            bail!("count publication inputs or metadata plan changed during admission; retry");
        }
        if plan.covers(&current) {
            break (work, resumed);
        }
        // Sibling workers legitimately grow project-wide catalog estimates. They
        // change capacity needs, not this producer's scientific identity. Drop all
        // decoded foreign proof and CPU claims before admitting the larger bundle.
        plan = current;
        request = plan.request(db, source, inspection_memory)?;
        db.append_event(
            "quant",
            Some(&artifacts.run_accession),
            "publication resources replanned",
            serde_json::json!({"model":"quant-publication-v1", "request":request}),
        )?;
        foreign = resumed.map(SharedResult::suspend).transpose()?;
        drop(work);
        db.check_job()?;
        if started.elapsed() >= resources.timeout() {
            bail!("count publication catalog kept growing during resource admission; retry");
        }
    };
    let work = Arc::new(work);
    let bounded = generation.admit_publication(work.clone(), plan.metadata.limits)?;
    bounded.append_event(
        "quant",
        Some(&artifacts.run_accession),
        "publication resources admitted",
        serde_json::json!({"model":"quant-publication-v1", "reservation":work.snapshot()}),
    )?;
    Ok(Admitted {
        db: bounded,
        max_json_bytes: plan.metadata.limits.max_json_bytes,
        work,
        foreign,
    })
}

/// Pressure relief belongs to an actual memory wait, not to the ownership fence.
pub(super) fn reserve(
    db: &Database,
    resources: &ExecutionResources,
    index_group: &QuantIndexGroup,
    phases: Vec<(&str, ResourceRequest)>,
) -> Result<Vec<ResourceReservation>> {
    resources.reserve_bundle_with_wait(phases, &|| db.check_job(), &|wait| {
        if wait.resource == "memory" && resources.pool().snapshot()?.cpu_threads == 0 {
            index_group.release_idle()?;
        }
        Ok(())
    })
}

/// Final mutable provenance is written only after the complete phase is admitted.
pub(super) fn write_reference_binding(
    db: &Database,
    artifacts: &QuantArtifacts,
    reference: &ReferenceSelection,
    cap: u64,
) -> Result<()> {
    let mut manifest: rnaa_core::StageManifest = serde_json::from_slice(
        &db.read_inspection_document(&artifacts.manifest_path, "quantification manifest")?,
    )?;
    manifest.parameters["reference_binding"] = serde_json::to_value(reference)?;
    let text = rnaa_core::util::serialize_json_checked(&manifest, Some(cap), &|| db.check_job())?;
    rnaa_core::util::publish_file_checked(
        &artifacts.manifest_path,
        |staged| {
            fs::write(staged, &text)?;
            Ok(())
        },
        &|| db.check_job(),
    )
}

/// The producer's recorded hashes authorize publication; do not promote whatever
/// new bytes happen to be present into a new authoritative output witness.
pub(super) fn verify_producer_outputs(
    db: &Database,
    artifacts: &QuantArtifacts,
) -> Result<[rnaa_core::ManifestArtifact; 2]> {
    let manifest: rnaa_core::StageManifest = serde_json::from_slice(
        &db.read_inspection_document(&artifacts.manifest_path, "quantification manifest")?,
    )?;
    if manifest.schema_version != 1
        || manifest.stage != "quant"
        || manifest.id != artifacts.run_accession
        || manifest.output_artifacts.len() != 2
    {
        bail!("quantification producer manifest has an invalid output contract");
    }
    let expected = |path: &std::path::Path| -> Result<rnaa_core::ManifestArtifact> {
        let matches = manifest
            .output_artifacts
            .iter()
            .filter(|file| std::path::Path::new(&file.path) == path)
            .collect::<Vec<_>>();
        if matches.len() != 1
            || matches[0].checksum_type != "sha256"
            || !matches[0].matches_file_checked(|| db.check_job())?
        {
            bail!(
                "quantification output differs from its recorded producer witness: {}",
                path.display()
            );
        }
        Ok(matches[0].clone())
    };
    Ok([
        expected(&artifacts.abundance_h5)?,
        expected(&artifacts.run_info_json)?,
    ])
}

#[cfg(test)]
mod tests;
