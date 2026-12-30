//! Shared publication contracts for cohort analysis outputs.
pub(crate) mod annotations;
pub(crate) mod corr;
mod corr_adjustment;
mod corr_contract;
mod corr_execution;
mod corr_metadata;
mod corr_modules;
mod corr_preparation;
#[cfg(test)]
mod corr_publication;
mod currency;
pub(crate) mod custom_matrix;
pub(crate) mod de;
mod de_inputs;
mod de_resources;
pub(crate) mod draw_cache;
pub(crate) mod draws;
pub(crate) mod geneset;
pub(crate) mod inputs;
pub(crate) mod isoforms;
pub(crate) mod producer;
mod publication;
mod reuse;
mod shared_corr;
mod shared_de;
mod views;
use anyhow::Result;
use rnaa_storage::model::{ArtifactRecord, StageOutput};
use rnaa_storage::{Database, Fence, ManifestArtifact, error::Condition, state::ProjectStageState};
use std::collections::BTreeMap;
use std::path::PathBuf;

pub(crate) const DE_EVENTS: [&str; 2] = ["stage started", "stage completed"];
pub(crate) const CORR_EVENTS: [&str; 2] = ["corr stage started", "corr stage completed"];

fn computation_result<T>(db: &Database, stage: &str, result: Result<T>) -> Result<T> {
    result.or_else(|error| {
        let message = format!("{error:#}");
        let event = if stage == "corr" {
            "corr stage failed"
        } else {
            "stage failed"
        };
        db.set_project_stage_state(stage, ProjectStageState::Failed, Some(&message))?;
        db.append_event(stage, None, event, serde_json::json!({"error": message}))?;
        Err(error)
    })
}

fn prepare_analysis_artifacts(
    db: &Database,
    outputs: &[StageOutput],
    mut expected: BTreeMap<PathBuf, ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<Vec<ArtifactRecord>> {
    let roles: BTreeMap<_, _> = outputs.iter().map(|(kind, path)| (path, *kind)).collect();
    roles
        .into_iter()
        .map(|(path, kind)| {
            fence.poll()?;
            let witness = expected.remove(path).ok_or_else(|| {
                Condition::InputChanged.with_message(format_args!(
                    "analysis output lacks its producer witness: {}",
                    path.display()
                ))
            })?;
            Ok(ArtifactRecord::local(db.project_id(), None, kind, witness))
        })
        .collect()
}
