//! Exact metadata and admitted HDF5 validation before adopting a DE source.
use super::*;
#[allow(clippy::too_many_arguments)]
pub(in crate::analysis) fn find(
    claim: &SharedResultClaim,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
    db: &Database,
    resources: &ExecutionResources,
) -> Result<Option<SharedResult>> {
    let names = data_names(contrasts)?;
    claim.find_mapped(
        db,
        resources,
        &|source| {
            // A CPU-only wait must not retain the foreign metadata prefix.
            // Reconstruct under a complete source + validation bundle as well.
            let token = source.suspend()?;
            let mut claims = resources
                .reserve_bundle(
                    vec![
                        ("shared-de.source", token.metadata_request()),
                        (
                            "shared-de.metadata",
                            ResourceRequest {
                                cpu_threads: 1,
                                ..Default::default()
                            },
                        ),
                    ],
                    &|| db.check_job(),
                )?
                .into_iter();
            let source =
                token.resume(claims.next().context("shared de metadata claim missing")?)?;
            let validation = claims
                .next()
                .context("shared de validation claim missing")?;
            let valid = metadata(&source, frozen, config, &names)?;
            drop(validation);
            if !valid {
                return Ok(None);
            }
            let dir = directory(&source);
            let max = names
                .iter()
                .map(|name| source.artifact_path(&dir.join(name)).map(|f| f.bytes))
                .collect::<Result<Vec<_>>>()?
                .into_iter()
                .max()
                .unwrap_or(0);
            let request = ResourceRequest {
                cpu_threads: 1,
                memory_bytes: BASE
                    .checked_add(max / 64)
                    .context("shared DE header memory overflow")?,
                disks: vec![DiskRequest {
                    path: std::env::temp_dir(),
                    bytes: max,
                }],
            };
            let token = source.suspend()?;
            let mut claims = resources
                .reserve_bundle(
                    vec![
                        ("shared-de.source", token.metadata_request()),
                        ("shared-de.inspect", request),
                    ],
                    &|| db.check_job(),
                )?
                .into_iter();
            let source =
                token.resume(claims.next().context("shared DE metadata claim missing")?)?;
            let _header = claims.next().context("shared DE header claim missing")?;
            if !headers(&source, &names, db)? {
                return Ok(None);
            }
            Ok(Some(source))
        },
        &|| Ok(()),
    )
}
fn metadata(
    source: &SharedResult,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    config: &ProjectConfig,
    names: &[String],
) -> Result<bool> {
    let dir = directory(source);
    let manifest: StageManifest = source.read_json(&dir.join("deseq2_manifest.json"))?;
    let descriptor: Value = source.read_json(&dir.join("rnaa_deseq2_request.json"))?;
    let saved: StageRequest<Value> =
        serde_json::from_value(manifest.parameters["request"].clone())?;
    let described: StageRequest<Value> = serde_json::from_value(descriptor["request"].clone())?;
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
        || manifest.parameters["de_algorithm_version"] != rnaa_stages::deseq2::DE_ALGORITHM_VERSION
        || manifest.parameters["dispersion_fit_policy"]
            != rnaa_stages::deseq2::DISPERSION_FIT_POLICY
        || manifest.parameters["transform"] != config.deseq2.transform
        || manifest.parameters["counts_from_abundance"] != config.deseq2.counts_from_abundance
        || descriptor["input_witnesses"] != serde_json::to_value(&manifest.input_artifacts)?
    {
        return Ok(false);
    }
    let model: rnaa_stages::design::DesignContract =
        source.read_json(&dir.join("model_design.json"))?;
    if serde_json::to_value(model.scientific())? != saved.parameters["design_contract"] {
        return Ok(false);
    }
    let mut required = names.to_vec();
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
    Ok(true)
}
fn headers(source: &SharedResult, names: &[String], db: &Database) -> Result<bool> {
    let dir = directory(source);
    let manifest: StageManifest = source.read_json(&dir.join("deseq2_manifest.json"))?;
    let model: rnaa_stages::design::DesignContract =
        source.read_json(&dir.join("model_design.json"))?;
    let genes = manifest.parameters["genes"]
        .as_u64()
        .filter(|n| *n > 0)
        .context("shared DE has no gene count")?;
    let samples = &model.samples;
    for name in names {
        let file = source.artifact_path(&dir.join(name))?;
        if name == "size_factors.h5" || name.starts_with("de_") {
            let shape =
                rnaa_stages::analysis_tables::inspect_hdf5_checked(file, &|| db.check_job())?;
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
}
