//! Complete foreign DE/normalization results become new local fenced generations.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ContrastSpec, Database, ManifestArtifact, ProjectConfig, ProjectPaths, StageManifest,
    fingerprint::StageRequest,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SharedResultClaim, SharedStore},
    util::{now_rfc3339, write_json_pretty_checked},
};
use rnaa_stages::{
    analysis_request::{AnalysisRequest, DeOptions, FrozenAnalysisRequest},
    corr::MetadataInputPlan,
};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
const BASE: u64 = 64 * 1024 * 1024;
mod source;
pub(super) use source::find;
pub(super) fn store(paths: &ProjectPaths, config: &ProjectConfig) -> Result<Option<SharedStore>> {
    crate::storage::resolve_shared_root(config, &paths.root)
        .map(|path| SharedStore::open(&path))
        .transpose()
}
pub(super) fn data_names(contrasts: &[ContrastSpec]) -> Result<Vec<String>> {
    let mut names = [
        "gene_counts.h5",
        "gene_norm_counts.h5",
        "vst.h5",
        "size_factors.h5",
    ]
    .map(str::to_owned)
    .to_vec();
    for contrast in contrasts {
        names.push(format!("de_{}.h5", contrast.name));
    }
    let mut seen = std::collections::BTreeSet::new();
    for name in &names {
        if Path::new(name).components().count() != 1 || !seen.insert(name) {
            bail!("DE output names must be unique file names");
        }
    }
    Ok(names)
}
fn directory(result: &SharedResult) -> PathBuf {
    result
        .head()
        .payload_path
        .join("de")
        .join(&result.head().subject)
}
pub(super) struct CopyAdmission {
    pub cap: u64,
    pub metadata: MetadataInputPlan,
    _reservation: ResourceReservation,
}
impl CopyAdmission {
    pub fn memory_bytes(&self) -> u64 {
        self._reservation.snapshot().requested.memory_bytes
    }
}
pub(super) fn admit(
    source: SharedResult,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    names: &[String],
    store: &SharedStore,
    paths: &ProjectPaths,
    db: &Database,
    resources: &ExecutionResources,
) -> Result<(SharedResult, CopyAdmission)> {
    let sheet = frozen
        .inputs()
        .iter()
        .find(|s| s.kind == "SAMPLESHEET")
        .context("shared DE samplesheet missing")?;
    // Fixed-buffer shape inspection precedes admission; no decoded table survives.
    let metadata =
        MetadataInputPlan::capture_checked(Path::new(&sheet.path), Some(sheet.bytes), &|| {
            db.check_job()
        })?;
    if metadata.source().checksum != sheet.checksum {
        bail!("shared DE metadata changed before admission");
    }
    let dir = directory(&source);
    let bytes = names.iter().try_fold(0u64, |n, name| {
        n.checked_add(source.artifact_path(&dir.join(name))?.bytes)
            .context("shared DE payload overflow")
    })?;
    let observations = frozen
        .inputs()
        .iter()
        .filter(|f| matches!(f.kind.as_str(), "SAMPLESHEET" | "SAMPLESHEET_SOURCE"))
        .try_fold(0u64, |n, f| {
            n.checked_add(f.bytes)
                .context("shared DE source metadata overflow")
        })?;
    let original = source
        .artifact_path(&dir.join("deseq2_manifest.json"))?
        .bytes;
    let cap = original
        .checked_mul(4)
        .and_then(|n| n.checked_add(frozen.descriptor_bytes().checked_mul(4)?))
        .and_then(|n| n.checked_add(metadata.output_bytes().checked_mul(4)?))
        .and_then(|n| n.checked_add(65536))
        .context("shared DE metadata cap overflow")?;
    let memory = frozen
        .memory_bytes()
        .checked_add(metadata.memory_bytes())
        .and_then(|n| n.checked_add(cap.checked_mul(64)?))
        .context("shared DE copy memory overflow")?;
    if memory
        .checked_add(source.retained_memory_bytes())
        .is_none_or(|n| n > resources.limits().memory_bytes)
    {
        bail!("shared DE metadata and copy exceed available memory");
    }
    let request = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: memory,
        disks: vec![
            DiskRequest {
                path: paths.root.clone(),
                bytes: bytes
                    .checked_add(
                        cap.checked_mul(8)
                            .context("shared DE publication cap overflow")?,
                    )
                    .and_then(|n| n.checked_add(observations))
                    .context("shared DE disk overflow")?,
            },
            DiskRequest {
                path: store.root().into(),
                bytes: 16 * 1024 * 1024,
            },
        ],
    };
    let source = source.suspend()?;
    let mut reservations = resources
        .reserve_bundle(
            vec![
                ("shared-de.source", source.metadata_request()),
                ("shared-de.copy", request),
            ],
            &|| db.check_job(),
        )?
        .into_iter();
    let source = source.resume(
        reservations
            .next()
            .context("shared DE metadata claim missing")?,
    )?;
    let reservation = reservations
        .next()
        .context("shared DE copy claim missing")?;
    Ok((
        source,
        CopyAdmission {
            cap,
            metadata,
            _reservation: reservation,
        },
    ))
}
pub(super) fn materialize(
    ctx: crate::context::StageCtx<'_>,
    source: &SharedResult,
    admission: &CopyAdmission,
    request: &mut AnalysisRequest<DeOptions>,
    names: &[String],
    payload: &Path,
) -> Result<Vec<PathBuf>> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    request.verify_current_settings(db)?;
    request.verify_inputs_checked(&|| db.check_job())?;
    source.verify_current()?;
    let dir = paths.de_project_dir(db.project_id());
    std::fs::create_dir_all(&dir)?;
    let source_dir = directory(source);
    let mut outputs = Vec::new();
    for name in names {
        let target = dir.join(name);
        source.copy_path(&source_dir.join(name), &target)?;
        outputs.push(target);
    }
    let sample_sheet = PathBuf::from(
        &request
            .inputs
            .iter()
            .find(|s| s.kind == "SAMPLESHEET")
            .context("DE samplesheet missing")?
            .path,
    );
    let table = MetadataInputPlan::capture_checked(
        &sample_sheet,
        Some(admission.metadata.source().bytes),
        &|| db.check_job(),
    )?;
    if table.memory_bytes() > admission.metadata.memory_bytes() {
        bail!("DE metadata grew after shared admission");
    }
    let samples =
        request.write_reused_metadata_checked(&table, config, &dir, admission.cap, &|| {
            db.check_job()
        })?;
    outputs.extend([
        dir.join("model_design.json"),
        dir.join("sample_metadata.tsv"),
    ]);
    let receipt = payload.join("support/shared_de_source.json");
    std::fs::create_dir_all(receipt.parent().unwrap())?;
    source.copy_path(&source_dir.join("deseq2_manifest.json"), &receipt)?;
    let mut manifest: StageManifest = source.read_json(&source_dir.join("deseq2_manifest.json"))?;
    let mut origin = source.origin();
    origin["producer_times"] =
        json!({"started_at":manifest.started_at,"finished_at":manifest.finished_at});
    origin["producer_manifest"] = serde_json::to_value(ManifestArtifact::snapshot_checked(
        "SHARED_DE_SOURCE",
        &receipt,
        || db.check_job(),
    )?)?;
    manifest.id = db.project_id().into();
    manifest.started_at = now_rfc3339();
    manifest.finished_at = now_rfc3339();
    manifest.set_shared_result(origin);
    manifest.parameters["execution"] = json!("shared_result_reuse");
    manifest.parameters["sample_plan"] = serde_json::to_value(&samples)?;
    let find = |role: &str| {
        request
            .inputs
            .iter()
            .find(|s| s.kind == role)
            .map(|s| s.checksum.clone())
    };
    let abundances = request
        .inputs
        .iter()
        .filter_map(|f| {
            f.kind
                .strip_prefix("ABUNDANCE:")
                .map(|id| (id.to_owned(), f.checksum.clone()))
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    manifest.parameters["input_checksums"] = json!({"samplesheet_sha256":find("SAMPLESHEET"),"tx2gene_sha256":find("TX2GENE"),"abundance_sha256":abundances});
    manifest.parameters["resource_execution"] =
        serde_json::to_value(admission._reservation.snapshot())?;
    manifest.input_artifacts = request.inputs.clone();
    manifest.output_artifacts.clear();
    manifest.notes=vec!["Verified complete normalization/DE science reused from a shared project generation. Current local metadata and input lineage authorize publication; shared_result and its sealed source receipt identify producer fitting observations.".into()];
    let path = dir.join("deseq2_manifest.json");
    write_json_pretty_checked(&path, &manifest, Some(admission.cap), &|| db.check_job())?;
    outputs.push(path);
    source.verify_current()?;
    db.append_event(
        request.request.stage.as_str(),
        None,
        "complete scientific analysis result reused across projects",
        json!({"origin":manifest.shared_result(),"request_sha256":request.request.digest()?}),
    )?;
    Ok(outputs)
}
