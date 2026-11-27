//! Reference admission shared by quantification and cohort analysis.
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ReferenceBundle,
    error::Condition,
    references::{ReferenceScope, ReferenceSelection},
};

pub(crate) fn pin(
    db: &Database,
    bundle: &ReferenceBundle,
    config: &ProjectConfig,
    scope: ReferenceScope,
) -> Result<ReferenceSelection> {
    let selected = db
        .selected_reference()?
        .context("no verified reference is selected; prepare references first")?;
    if !selected.matches_bundle(bundle) {
        return Err(Condition::InputChanged
            .with_message("selected reference changed while preparing the workflow; retry"));
    }
    selected.verify_catalog(db, config, scope)?;
    Ok(selected)
}
pub(crate) fn bind<P>(
    request: &mut rnaa_stages::analysis_request::AnalysisRequest<P>,
    selection: &ReferenceSelection,
) -> Result<()> {
    request.request.dependencies.insert(
        "reference".into(),
        selection.fingerprint(ReferenceScope::Analysis)?,
    );
    Ok(())
}

pub(crate) struct Status {
    pub(crate) selection: Option<ReferenceSelection>,
    pub(crate) reason: Option<String>,
}
pub(crate) fn refresh_status(db: &Database, config: &ProjectConfig) -> Result<Status> {
    let selection = db.selected_reference()?;
    let reason = match &selection {
        Some(value) => value
            .verify_current(db, config, ReferenceScope::Analysis, &Fence::never())
            .err()
            .map(|error| format!("{error:#}")),
        None => Some("no verified reference selected".into()),
    };
    if let Some(reason) = &reason {
        db.with_idle_analysis(|db| {
            let disk = ProjectConfig::load(
                &std::path::Path::new(&db.project()?.root_dir).join("rnaa.toml"),
            )?;
            if rnaa_storage::references::ReferencePolicy::from_config(&disk)
                != rnaa_storage::references::ReferencePolicy::from_config(config)
            {
                return Ok(());
            }
            db.atomic(|db| {
                if db
                    .selected_reference()?
                    .map(|value| value.generation.generation_id)
                    != selection
                        .as_ref()
                        .map(|value| value.generation.generation_id.clone())
                {
                    return Ok(());
                }
                if db.invalidate_analysis(rnaa_storage::AnalysisInvalidation::Completed, reason)? {
                    db.append_event(
                        "refs",
                        None,
                        "reference validity changed",
                        serde_json::json!({"reason":reason}),
                    )?;
                }
                Ok(())
            })
        })?;
    }
    Ok(Status { selection, reason })
}
