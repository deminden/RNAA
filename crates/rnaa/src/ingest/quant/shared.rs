//! Adopt a complete verified native count result with current local input lineage.
use super::*;
use rnaa_core::ManifestArtifact;
use rnaa_core::fingerprint::{InputIdentity, StageRequest};
use rnaa_core::resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation};
use rnaa_core::shared_store::{SharedResult, SharedResultClaim, SharedStore};
use serde_json::{Value, json};
mod admission;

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
        // Unsealed legacy results are handled by their separate migration path.
        if db.scientific_request(&head.request_sha256)?.is_some() {
            store.register_result(db, &head)?;
        }
    }
    Ok(())
}

fn validate(result: &SharedResult, expected: &StageRequest<Value>) -> Result<bool> {
    let manifest = result.manifest()?;
    let saved: StageRequest<Value> =
        serde_json::from_value(manifest.parameters["request"].clone())?;
    if manifest.schema_version != 1
        || manifest.id != result.head().subject
        || manifest.stage != "quant"
        || serde_json::to_value(&saved)? != manifest.parameters["request"]
        || manifest
            .input_artifacts
            .iter()
            .any(|f| f.checksum_type != "sha256")
        || saved.digest()? != expected.digest()?
        || manifest.parameters["request_sha256"] != expected.digest()?
        || manifest.parameters["engine"] != "kallistors"
        || manifest.tool_versions.get("kallistors") != expected.engines.get("kallistors")
        || manifest.parameters["payload_format"] != rnaa_formats::quant_h5::FORMAT
        || manifest.output_artifacts.len() != 2
    {
        return Ok(false);
    }
    let mut inputs = manifest
        .input_artifacts
        .iter()
        .map(InputIdentity::from)
        .collect::<Vec<_>>();
    inputs.sort();
    let mut expected_inputs = expected.inputs.clone();
    expected_inputs.sort();
    if inputs != expected_inputs {
        return Ok(false);
    }
    for kind in [ArtifactKind::QuantAbundanceH5, ArtifactKind::QuantRunInfo] {
        let file = result.artifact(kind)?;
        if manifest
            .output_artifacts
            .iter()
            .filter(|output| {
                output.path == file.path
                    && output.checksum_type == file.checksum_type
                    && output.checksum == file.checksum
                    && output.bytes == file.bytes
            })
            .count()
            != 1
        {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(super) struct SharedQuantReuse {
    pub artifacts: QuantArtifacts,
    source: SharedResult,
    copy: ResourceReservation,
}
/// The shared-store lookup for one quantification request.
pub(super) struct Lookup<'a> {
    pub claim: &'a SharedResultClaim,
    pub shared: &'a SharedStore,
    pub request: &'a StageRequest<Value>,
    pub inputs: &'a [ManifestArtifact],
}

pub(super) fn materialize(
    ctx: crate::context::StageCtx<'_>,
    lookup: Lookup<'_>,
    run: &RunRecord,
    reference: &rnaa_core::ReferenceBundle,
    admission: &ExecutionResources,
    index_group: &QuantIndexGroup,
) -> Result<Option<SharedQuantReuse>> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    let Lookup {
        claim,
        shared,
        request,
        inputs,
    } = lookup;
    let Some(result) = admission::find(db, claim, request, admission, index_group)? else {
        return Ok(None);
    };
    let output = paths.quant_run_dir(&run.run_accession, &config.quant.engine);
    let kinds = [ArtifactKind::QuantAbundanceH5, ArtifactKind::QuantRunInfo];
    let payload = kinds.iter().try_fold(0_u64, |n, kind| {
        n.checked_add(result.artifact(*kind)?.bytes)
            .context("shared result output size overflow")
    })?;
    let input_bytes = rnaa_core::util::json_size_checked(inputs, &|| db.check_job())?;
    let manifest_cap = result
        .artifact(ArtifactKind::Manifest)?
        .bytes
        .checked_mul(4)
        .and_then(|n| n.checked_add(input_bytes.checked_mul(4)?))
        .and_then(|n| n.checked_add(65536))
        .context("shared result manifest size overflow")?;
    let shared_h5_bytes = result.artifact(ArtifactKind::QuantAbundanceH5)?.bytes;
    let (result, reservation) = admission::reserve(
        db,
        admission,
        index_group,
        result,
        "shared_result.copy",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: manifest_cap
                .checked_mul(64)
                .and_then(|n| n.checked_add(128 * 1024))
                .context("shared result memory size overflow")?,
            disks: vec![
                DiskRequest {
                    path: output.clone(),
                    bytes: payload
                        .checked_add(
                            manifest_cap
                                .checked_mul(2)
                                .context("shared result manifest disk size overflow")?,
                        )
                        .context("shared result disk size overflow")?,
                },
                DiskRequest {
                    path: shared.root().into(),
                    bytes: shared_h5_bytes,
                },
            ],
        },
    )?;
    // Revalidate the consumer witnesses after any admission wait, before copying.
    for input in inputs {
        if !input.matches_file_checked(|| db.check_job())? {
            bail!("quantification input changed before shared reuse");
        }
    }
    fs::create_dir_all(&output)?;
    let mut manifest = local_manifest(&result, &reservation, request, inputs, reference, run)?;
    for (kind, name) in kinds.into_iter().zip(["abundance.h5", "run_info.json"]) {
        let target = output.join(name);
        result.copy(kind, &target)?;
        manifest
            .output_artifacts
            .push(ManifestArtifact::snapshot_checked(
                &name.to_ascii_uppercase(),
                &target,
                || db.check_job(),
            )?);
    }
    manifest.notes=vec!["Complete native quantification reused from a verified shared project generation. HDF5 values and run statistics retain the original computation; shared_result records its provenance and execution observations. Current inputs/reference authorize this local publication.".into()];
    let manifest_path = output.join("rnaa_quant_manifest.json");
    let bytes =
        rnaa_core::util::serialize_json_checked(&manifest, Some(manifest_cap), &|| db.check_job())?;
    rnaa_core::util::publish_file_checked(
        &manifest_path,
        |staged| {
            fs::write(staged, &bytes)?;
            Ok(())
        },
        &|| db.check_job(),
    )?;
    result.verify_current()?;
    db.append_event(
        "quant",
        Some(&run.run_accession),
        "complete scientific result reused across projects",
        json!({"origin":manifest.parameters["shared_result"],"request_sha256":request.digest()?}),
    )?;
    Ok(Some(SharedQuantReuse {
        artifacts: QuantArtifacts {
            run_accession: run.run_accession.clone(),
            abundance_h5: output.join("abundance.h5"),
            run_info_json: output.join("run_info.json"),
            manifest_path,
            out_dir: output,
        },
        source: result,
        copy: reservation,
    }))
}

/// The producer's manifest re-issued for this project: the producer's
/// execution observations move under `shared_result`, and the current request,
/// inputs and reference authorize the copy.
fn local_manifest(
    result: &rnaa_core::shared_store::SharedResult,
    reservation: &rnaa_core::resources::ResourceReservation,
    request: &StageRequest<Value>,
    inputs: &[ManifestArtifact],
    reference: &rnaa_core::ReferenceBundle,
    run: &RunRecord,
) -> Result<rnaa_core::StageManifest> {
    let mut manifest = result.manifest()?;
    let original_times =
        json!({"started_at":manifest.started_at,"finished_at":manifest.finished_at});
    let mut origin = result.origin();
    origin["producer_manifest_sha256"] = json!(result.artifact(ArtifactKind::Manifest)?.checksum);
    origin["producer_times"] = original_times;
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
    manifest.parameters["shared_result"] = origin;
    manifest.parameters["request"] = serde_json::to_value(request)?;
    manifest.parameters["request_sha256"] = json!(request.digest()?);
    manifest.parameters["input_lineage"] = serde_json::to_value(inputs)?;
    manifest.parameters["execution"] = json!("shared_result_reuse");
    manifest.parameters["resource_execution"] = json!({"copy_reservation":reservation.snapshot()});
    manifest.parameters["index"] = json!(reference.kallisto_index_path);
    manifest.parameters["reference_manifest"] = json!(reference.manifest_path);
    manifest.id = run.run_accession.clone();
    manifest.started_at = now_rfc3339();
    manifest.finished_at = now_rfc3339();
    manifest.input_artifacts = inputs.to_vec();
    manifest.output_artifacts.clear();
    Ok(manifest)
}
