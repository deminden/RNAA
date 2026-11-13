//! Authenticate original numerical producer witnesses before metadata resealing.
use anyhow::{Context, Result, bail};
use rnaa_core::{Database, ManifestArtifact, ProjectPaths, StageManifest};
use std::{collections::BTreeMap, path::PathBuf};
pub(in crate::analysis) fn verify_producer_outputs(
    db: &Database,
    paths: &ProjectPaths,
    data: &[PathBuf],
) -> Result<Vec<ManifestArtifact>> {
    let mut documents = vec![(paths.manifest_path("corr", db.project_id()), "corr")];
    let module = paths
        .corr_project_dir(db.project_id())
        .join("module_fgsea_manifest.json");
    if module.try_exists()? {
        documents.push((module, "module_gsea"));
    }
    let mut files = BTreeMap::<String, ManifestArtifact>::new();
    for (path, stage) in documents {
        let manifest: StageManifest = serde_json::from_slice(
            &db.read_inspection_document(&path, "correlation producer manifest")?,
        )?;
        if manifest.schema_version != 1 || manifest.stage != stage || manifest.id != db.project_id()
        {
            bail!("correlation producer manifest identity differs from its generation");
        }
        for file in manifest
            .output_artifacts
            .into_iter()
            .chain(manifest.input_artifacts)
        {
            if !data
                .iter()
                .any(|path| path == std::path::Path::new(&file.path))
            {
                continue;
            }
            if file.checksum_type != "sha256" || !file.matches_file_checked(|| db.check_job())? {
                bail!(
                    "correlation producer output changed before resealing: {}",
                    file.path
                );
            }
            if let Some(previous) = files.get(&file.path) {
                if previous.checksum != file.checksum || previous.bytes != file.bytes {
                    bail!("correlation producer witnesses disagree");
                }
            } else {
                files.insert(file.path.clone(), file);
            }
        }
    }
    db.check_job()
        .context("correlation producer verification cancelled")?;
    Ok(files.into_values().collect())
}
