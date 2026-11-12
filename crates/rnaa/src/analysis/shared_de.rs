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
#[allow(clippy::too_many_arguments)]
pub(super) fn find(
    claim: &SharedResultClaim,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
    db: &Database,
    resources: &ExecutionResources,
) -> Result<Option<SharedResult>> {
    let names = data_names(contrasts)?;
    claim.find_checked(
        db,
        resources,
        &|source| {
            let dir = directory(source);
            let manifest: StageManifest = source.read_json(&dir.join("deseq2_manifest.json"))?;
            let descriptor: Value = source.read_json(&dir.join("rnaa_deseq2_request.json"))?;
            let saved: StageRequest<Value> =
                serde_json::from_value(manifest.parameters["request"].clone())?;
            let described: StageRequest<Value> =
                serde_json::from_value(descriptor["request"].clone())?;
            if manifest.schema_version != 1
                || manifest.stage != "deseq2"
                || manifest.id != source.head().subject
                || saved.stage != frozen.result_key().stage()
                || saved.digest()? != frozen.digest()
                || described.digest()? != frozen.digest()
                || descriptor["schema_version"] != 1
                || descriptor["request_sha256"] != frozen.digest()
                || manifest.parameters["request_sha256"] != frozen.digest()
                || manifest.parameters["de_engine"] != "rsdeseq2"
                || manifest.tool_versions.get("rsdeseq2").map(String::as_str)
                    != Some(rnaa_stages::engines::RSDESEQ2)
                || manifest.parameters["de_algorithm_version"]
                    != rnaa_stages::deseq2::DE_ALGORITHM_VERSION
                || manifest.parameters["dispersion_fit_policy"]
                    != rnaa_stages::deseq2::DISPERSION_FIT_POLICY
                || manifest.parameters["transform"] != config.deseq2.transform
                || manifest.parameters["counts_from_abundance"]
                    != config.deseq2.counts_from_abundance
                || descriptor["input_witnesses"] != serde_json::to_value(&manifest.input_artifacts)?
            {
                return Ok(false);
            }
            let model: rnaa_stages::design::DesignContract =
                source.read_json(&dir.join("model_design.json"))?;
            if serde_json::to_value(model.scientific())? != saved.parameters["design_contract"] {
                return Ok(false);
            }
            let genes = manifest.parameters["genes"]
                .as_u64()
                .filter(|n| *n > 0)
                .context("shared DE has no gene count")?;
            let samples = &model.samples;
            let mut required = names.clone();
            required.extend(["model_design.json".into(), "sample_metadata.tsv".into()]);
            if manifest.output_artifacts.len() != required.len() {
                return Ok(false);
            }
            for name in &required {
                let file = source.artifact_path(&dir.join(name))?;
                if !manifest.output_artifacts.iter().any(|saved| {
                    saved.path == file.path
                        && saved.bytes == file.bytes
                        && saved.checksum == file.checksum
                        && saved.checksum_type == file.checksum_type
                }) {
                    return Ok(false);
                }
            }
            let max = names
                .iter()
                .map(|name| source.artifact_path(&dir.join(name)).map(|f| f.bytes))
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .max()
                .unwrap_or(0);
            let memory = BASE
                .checked_add(max / 64)
                .context("shared DE header memory overflow")?;
            if memory
                .checked_add(source.retained_memory_bytes())
                .is_none_or(|n| n > resources.limits().memory_bytes)
            {
                bail!("shared DE metadata and headers exceed available memory");
            }
            let _header = resources.reserve(
                "shared-de.inspect",
                ResourceRequest {
                    cpu_threads: 1,
                    memory_bytes: memory,
                    disks: vec![DiskRequest {
                        path: std::env::temp_dir(),
                        bytes: max,
                    }],
                },
                &|| db.check_job(),
            )?;
            for name in &names {
                let file = source.artifact_path(&dir.join(name))?;
                if name == "size_factors.h5" || name.starts_with("de_") {
                    let shape = rnaa_stages::analysis_tables::inspect_hdf5_checked(file, &|| {
                        db.check_job()
                    })?;
                    let (kind, rows) = if name == "size_factors.h5" {
                        (
                            rnaa_formats::table_h5::TableKind::SizeFactors,
                            samples.len() as u64,
                        )
                    } else {
                        (rnaa_formats::table_h5::TableKind::DeResults, genes)
                    };
                    if shape.kind != kind || shape.rows != rows {
                        return Ok(false);
                    }
                } else {
                    let reader = rnaa_stages::matrix_io::open_hdf5(file, &|| db.check_job())?;
                    let shape = reader.shape();
                    let kind = if name == "gene_counts.h5" {
                        rnaa_formats::matrix_h5::MatrixKind::Counts
                    } else {
                        rnaa_formats::matrix_h5::MatrixKind::Expression
                    };
                    let labels = samples.iter().map(|s| s.len() as u64).sum::<u64>();
                    if shape.rows != genes
                        || shape.columns != samples.len() as u64
                        || shape.kind != kind
                        || shape.column_id_bytes != labels
                    {
                        return Ok(false);
                    }
                    if reader.columns(&|| db.check_job())? != *samples {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        },
        &|| Ok(()),
    )
}
pub(super) struct CopyAdmission {
    pub cap: u64,
    pub metadata: MetadataInputPlan,
    _reservation: ResourceReservation,
}
pub(super) fn admit(
    source: &SharedResult,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    names: &[String],
    store: &SharedStore,
    paths: &ProjectPaths,
    db: &Database,
    resources: &ExecutionResources,
) -> Result<CopyAdmission> {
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
    let dir = directory(source);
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
    let reservation = resources.reserve(
        "shared-de.copy",
        ResourceRequest {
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
        },
        &|| db.check_job(),
    )?;
    Ok(CopyAdmission {
        cap,
        metadata,
        _reservation: reservation,
    })
}
#[allow(clippy::too_many_arguments)]
pub(super) fn materialize(
    source: &SharedResult,
    admission: &CopyAdmission,
    request: &mut AnalysisRequest<DeOptions>,
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    names: &[String],
    payload: &Path,
) -> Result<Vec<PathBuf>> {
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
    manifest.parameters["shared_result"] = origin;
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
    db.append_event(request.request.stage.as_str(),None,"complete scientific analysis result reused across projects",json!({"origin":manifest.parameters["shared_result"],"request_sha256":request.request.digest()?}))?;
    Ok(outputs)
}
