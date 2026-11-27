//! Authenticate the producer's tables and the base correlation manifest.
use crate::analysis::publication::Admitted;
use anyhow::Result;
use rnaa_stages::analysis_request::verify_producer_payloads;
use rnaa_storage::{Fence, ManifestArtifact, ProjectPaths, StageManifest, error::Condition};
use std::{collections::BTreeMap, path::PathBuf};

pub(in crate::analysis) fn verify_producer_outputs(
    publication: &Admitted,
    paths: &ProjectPaths,
    data: &[PathBuf],
    execution: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<(StageManifest, BTreeMap<PathBuf, ManifestArtifact>)> {
    let files = verify_producer_payloads(execution, fence)?;
    let subject = publication.db.project_id();
    let manifest_path = paths.manifest_path("corr", subject);
    for path in data.iter().chain([&manifest_path]) {
        if !files.contains_key(path) {
            return Err(Condition::InputChanged.with_message(format_args!(
                "correlation payload lacks its execution/copy producer witness: {}",
                path.display()
            )));
        }
    }
    let base = &files[&manifest_path];
    if base.bytes > publication.max_json_bytes {
        return Err(Condition::ResourceRefused.with_message(
            "correlation producer manifest exceeds its admitted inspection byte limit",
        ));
    }
    let manifest: StageManifest = base.read_required_json(fence)?;
    if manifest.schema_version != 1 || manifest.stage != "corr" || manifest.id != subject {
        return Err(Condition::InputChanged
            .with_message("correlation producer manifest identity differs from its generation"));
    }
    Ok((manifest, files))
}
