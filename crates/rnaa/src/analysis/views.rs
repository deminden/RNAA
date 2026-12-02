//! Admit complete clone/copy fallbacks and retain every blob owner through commit.
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    ArtifactRecord, Database, Fence, ManifestArtifact,
    error::Condition,
    resources::ResourceReservation,
    shared_store::{PreparedViews, SharedStore, ViewBudget},
    util::{ByteDigest, json_compact_encoding_checked},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Plan {
    pub budget: ViewBudget,
    fingerprint: String,
}
impl Plan {
    pub fn capture(
        paths: &[PathBuf],
        producer: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let producer: BTreeMap<_, _> = producer
            .iter()
            .filter(|file| file.checksum_type == "sha256")
            .map(|file| (Path::new(&file.path), file))
            .collect();
        let mut files = Vec::new();
        for path in ordered_paths(paths)? {
            fence.poll()?;
            let file = producer.get(path).ok_or_else(|| {
                Condition::InputChanged.with_message(format_args!(
                    "analysis view lacks its producer witness: {}",
                    path.display()
                ))
            })?;
            files.push(file.with_kind("ANALYSIS_VIEW"));
        }
        let encoded = encode_views(&files, fence)?;
        Ok(Self {
            budget: ViewBudget::estimate(&files, encoded.bytes, fence)?,
            fingerprint: encoded.sha256,
        })
    }
}
fn encode_views(files: &[ManifestArtifact], fence: &Fence<'_>) -> Result<ByteDigest> {
    json_compact_encoding_checked(files, Some(16 * 1024 * 1024), fence)
}

fn ordered_paths(paths: &[PathBuf]) -> Result<BTreeSet<&Path>> {
    if paths.len() > 4096 {
        bail!("analysis views exceed the admitted output count");
    }
    let ordered: BTreeSet<_> = paths.iter().map(PathBuf::as_path).collect();
    if ordered.len() != paths.len() {
        bail!("duplicate analysis view path");
    }
    Ok(ordered)
}

pub(super) fn prepare(
    plan: &Plan,
    paths: &[PathBuf],
    db: &Database,
    store: &SharedStore,
    admission: &ResourceReservation,
    records: &mut [ArtifactRecord],
    fence: &Fence<'_>,
) -> Result<PreparedViews> {
    let mut files = Vec::new();
    let mut positions = Vec::new();
    for path in ordered_paths(paths)? {
        fence.poll()?;
        let position = records
            .iter()
            .position(|record| Path::new(&record.path) == path)
            .context("analysis view has no publication artifact")?;
        let file = ManifestArtifact {
            kind: "ANALYSIS_VIEW".into(),
            ..ManifestArtifact::from(&records[position])
        };
        file.require_current(
            fence,
            "analysis view payloads changed after publication admission",
        )?;
        files.push(file);
        positions.push(position);
    }
    if encode_views(&files, fence)?.sha256 != plan.fingerprint {
        return Err(Condition::InputChanged
            .with_message("analysis view payloads changed after publication admission"));
    }
    plan.budget.validate(db, store, admission)?;
    let blobs = store.prepare_batch_checked(db, &files, fence)?;
    let mut methods = BTreeMap::new();
    for ((file, blob), position) in files.iter().zip(&blobs).zip(positions) {
        let method = blob.publish_record(&mut records[position], admission, fence)?;
        methods.insert(&file.path, method);
    }
    db.append_event(
        admission.snapshot().owner.stage.as_str(),
        None,
        "analysis shared views prepared",
        serde_json::json!({"methods":methods,"files":files.len(),"model":"analysis-views-v1"}),
    )?;
    Ok(PreparedViews::new(blobs))
}
