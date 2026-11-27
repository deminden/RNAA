//! Adopt a complete verified native count result with current local input lineage.
use super::*;
use crate::context::StageCtx;
use rnaa_storage::ManifestArtifact;
use rnaa_storage::fingerprint::StageRequest;
use rnaa_storage::resources::{DiskRequest, ResourceRequest, ResourceReservation};
use rnaa_storage::shared_store::{SharedResult, SharedResultClaim, SharedStore};
use serde_json::{Value, json};
use std::path::Path;
mod admission;

#[derive(serde::Serialize)]
struct ReuseParameters<'a> {
    input_lineage: &'a [ManifestArtifact],
    resource_execution: CopyExecution<'a>,
    index: &'a Path,
    reference_manifest: &'a Path,
}

#[derive(serde::Serialize)]
struct CopyExecution<'a> {
    copy_reservation: &'a rnaa_storage::resources::ReservationSnapshot,
}

pub(super) fn store(db: &Database, config: &ProjectConfig) -> Result<Option<SharedStore>> {
    crate::storage::resolve_shared_root(config, db.path().parent().context("project has no root")?)
        .map(|root| SharedStore::open(&root))
        .transpose()
}

pub(super) fn register_current(db: &Database, config: &ProjectConfig, run: &str) -> Result<()> {
    if let Some(store) = store(db, config)? {
        let Some(head) = db.generation_head(OutputGroup::Quant, run)? else {
            return Ok(());
        };
        store.register_result(db, &head)?;
    }
    Ok(())
}

pub(super) struct CopySource {
    source: SharedResult,
    copy: ResourceReservation,
}
/// The shared-store lookup for one quantification request.
pub(super) struct Lookup<'a> {
    pub claim: &'a SharedResultClaim,
    pub shared: &'a SharedStore,
    pub request: &'a StageRequest<Value>,
    pub digest: &'a str,
    pub inputs: &'a [ManifestArtifact],
    pub reference_binding: &'a ReferenceSelection,
}

pub(super) fn materialize(
    ctx: StageCtx<'_>,
    lookup: Lookup<'_>,
    run: &RunRecord,
    reference: &rnaa_storage::ReferenceBundle,
    index_group: &QuantIndexGroup,
) -> Result<Option<(ProducedQuant, CopySource)>> {
    let StageCtx {
        project: ProjectCtx { paths, db, .. },
        fence,
        ..
    } = ctx;
    let Some(result) = admission::find(ctx, &lookup, index_group)? else {
        return Ok(None);
    };
    let Lookup {
        shared,
        inputs,
        reference_binding,
        digest,
        ..
    } = lookup;
    let artifacts = QuantArtifacts::for_run(paths, &run.run_accession);
    let output = &artifacts.out_dir;
    let kinds = QuantArtifacts::DATA_KINDS;
    let payload = kinds.iter().try_fold(0_u64, |n, kind| {
        n.checked_add(result.artifact(*kind)?.bytes)
            .context("shared result output size overflow")
    })?;
    let input_bytes = rnaa_storage::util::json_size_checked(inputs, fence)?;
    let manifest_cap = result
        .artifact(ArtifactKind::Manifest)?
        .bytes
        .checked_mul(4)
        .and_then(|n| n.checked_add(input_bytes.checked_mul(4)?))
        .and_then(|n| n.checked_add(65536))
        .context("shared result manifest size overflow")?;
    let shared_h5_bytes = result.artifact(ArtifactKind::QuantAbundanceH5)?.bytes;
    let (result, reservation) = super::publication::reserve_shared(
        ctx,
        index_group,
        "shared_result.copy",
        ResourceRequest::new(
            1,
            manifest_cap
                .checked_mul(64)
                .and_then(|n| n.checked_add(128 * 1024))
                .context("shared result memory size overflow")?,
            vec![
                DiskRequest::new(
                    output.to_path_buf(),
                    payload
                        .checked_add(
                            manifest_cap
                                .checked_mul(2)
                                .context("shared result manifest disk size overflow")?,
                        )
                        .context("shared result disk size overflow")?,
                ),
                DiskRequest::new(shared.root(), shared_h5_bytes),
            ],
        ),
        result.suspend(fence)?,
    )?;
    // Revalidate the consumer witnesses after any admission wait, before copying.
    for input in inputs {
        if !input.matches_file_checked(fence)? {
            bail!("quantification input changed before shared reuse");
        }
    }
    fs::create_dir_all(output)?;
    let mut manifest = local_manifest(&result, &reservation, &lookup, reference, run, fence)?;
    for ((kind, target), label) in kinds
        .into_iter()
        .zip(artifacts.data_paths())
        .zip(["ABUNDANCE.H5", "RUN_INFO.JSON"])
    {
        manifest
            .output_artifacts
            .push(result.copy(kind, target, fence)?.with_kind(label));
    }
    manifest.notes=vec!["Complete native quantification reused from a verified shared project generation. HDF5 values and run statistics retain the original computation; shared_result records its provenance and execution observations. Current inputs/reference authorize this local publication.".into()];
    let event = json!({"origin":manifest.shared_result(),"request_sha256":digest});
    let produced = ProducedQuant::write(
        artifacts,
        manifest,
        Some(reference_binding),
        manifest_cap,
        fence,
    )?;
    result.verify_current(fence)?;
    db.append_event(
        "quant",
        Some(&run.run_accession),
        "complete scientific result reused across projects",
        event,
    )?;
    Ok(Some((
        produced,
        CopySource {
            source: result,
            copy: reservation,
        },
    )))
}

/// The producer's manifest re-issued for this project: the producer's
/// execution observations move under `shared_result`, and the current request,
/// inputs and reference authorize the copy.
fn local_manifest(
    result: &rnaa_storage::shared_store::SharedResult,
    reservation: &rnaa_storage::resources::ResourceReservation,
    lookup: &Lookup<'_>,
    reference: &rnaa_storage::ReferenceBundle,
    run: &RunRecord,
    fence: &Fence<'_>,
) -> Result<rnaa_storage::StageManifest> {
    let Lookup {
        request,
        digest,
        inputs,
        ..
    } = *lookup;
    let mut manifest = result.manifest(fence)?;
    let mut origin = result.origin();
    origin["producer_manifest_sha256"] = json!(result.artifact(ArtifactKind::Manifest)?.checksum);
    let mut producer = serde_json::Map::new();
    for key in [
        "threads",
        "match_cache",
        "index_execution",
        "resource_execution",
        "fastq_execution",
        "input_lineage",
    ] {
        if let Some(value) = manifest
            .parameters
            .as_object_mut()
            .and_then(|params| params.remove(key))
        {
            producer.insert(key.into(), value);
        }
    }
    origin["producer_execution"] = Value::Object(producer);
    manifest.set_request(request, digest)?;
    manifest.extend_parameters(&ReuseParameters {
        input_lineage: inputs,
        resource_execution: CopyExecution {
            copy_reservation: reservation.snapshot(),
        },
        index: &reference.kallisto_index_path,
        reference_manifest: &reference.manifest_path,
    })?;
    manifest.record_shared_reuse(&run.run_accession, origin);
    manifest.input_artifacts = inputs.to_vec();
    manifest.output_artifacts.clear();
    Ok(manifest)
}
