//! Authenticate the selected DE producer and prepare its consumer's current metadata.
use super::corr_metadata::{Inputs, Prepared};
use super::inputs::{CountQc, validate_deseq2_quant_input};
use crate::context::ProjectCtx;
use anyhow::{Context, Result, anyhow};
use rnaa_stages::{analysis_request::DeProducerDescriptor, corr::MetadataInputPlan};
use rnaa_storage::{
    Database,
    error::{Condition, condition, tag},
    generations::OutputGroup,
    references::ReferenceScope,
};
use std::collections::BTreeSet;

pub(super) struct Budget {
    pub json_bytes: u64,
    pub table_memory_bytes: u64,
    pub output_bytes: u64,
}
/// Prepare the producer's metadata for `inputs`, reading the catalog through
/// `db` (which may carry tighter inspection limits than `inputs.db`).
pub(super) fn prepare(
    inputs: &Inputs<'_>,
    db: &Database,
    table: &MetadataInputPlan,
    budget: &Budget,
) -> Result<Prepared> {
    let Inputs {
        paths,
        currency,
        runs,
        staging,
        fence,
        ..
    } = *inputs;
    let config = &currency.config;
    let eligibility = &currency.eligibility;
    let head = db
        .generation_head(OutputGroup::De, db.project_id())?
        .context("missing committed DE producer; rerun normalize or deseq2")?;
    let directory = head.paths(paths)?.de_project_dir(db.project_id());
    let changed = |error| tag(error, Condition::InputChanged);
    if directory != paths.de_project_dir(db.project_id()) {
        return Err(changed(anyhow!(
            "selected DE producer changed while preparing correlation; retry with the current matrix"
        )));
    }
    let verified = db.prepare_generation_reuse(&head, fence)?.ok_or_else(|| {
        changed(anyhow!("current DE generation failed integrity verification; rerun deseq2 or normalize before correlation"))
    })?;
    let descriptor = DeProducerDescriptor::read_checked(
        &verified,
        &directory.join(super::shared_de::DESCRIPTOR),
        budget.json_bytes,
        fence,
    )?;
    if descriptor.dependency("reference")
        != Some(
            currency
                .reference_guard
                .fingerprint(ReferenceScope::Analysis)?
                .as_str(),
        )
    {
        return Err(changed(anyhow!(
            "DE matrix reference is stale; rerun normalize or deseq2 before correlation"
        )));
    }
    let mut admitted = true;
    for run in runs.iter().map(|run| run.run_accession.as_str()) {
        admitted &= db
            .with_idle_run(run, |db| {
                validate_deseq2_quant_input(
                    ProjectCtx::new(paths, db, config),
                    &currency.reference_guard,
                    run,
                    CountQc::Recheck,
                    fence,
                )
            })?
            .with_context(|| {
                format!("run {run} is busy; retry analysis after its worker finishes")
            })?;
    }
    if !admitted {
        return Err(changed(anyhow!(
            "DE count dependencies are stale; recover/recompute quantification and DE before correlation"
        )));
    }
    let samples = descriptor.samples().iter().collect::<BTreeSet<_>>();
    let expected = eligibility
        .cohort()
        .verify_catalog(db)?
        .iter()
        .filter(|run| eligibility.eligible.contains(&run.run_accession))
        .map(|run| Ok(rnaa_storage::cohorts::BiologicalSample::for_run(run)?.id))
        .collect::<Result<BTreeSet<_>>>()?;
    if descriptor.dependency("eligibility") != Some(eligibility.digest()?.as_str())
        || samples.into_iter().ne(&expected)
    {
        return Err(changed(anyhow!(
            "DE matrix cohort or QC policy is stale; rerun normalize or deseq2 before correlation"
        )));
    }
    let matrix = verified
        .file_witness(&directory.join("vst.h5"))
        .context("selected DE matrix is missing from its committed producer")?
        .with_kind("MATRIX");
    let filtered = super::inputs::capture_filtered_samplesheet(
        table,
        runs,
        staging,
        (budget.output_bytes, budget.table_memory_bytes),
        fence,
    )?;
    let stale = "DE metadata is stale; DE model settings or metadata schema are stale or invalid; rerun normalize or deseq2 before correlation. If you ran it with --design, set the same design under [deseq2] in rnaa.toml first";
    match descriptor.matches_metadata_checked(&filtered, config, fence) {
        Ok(true) => {}
        Ok(false) => return Err(changed(anyhow!("{stale}"))),
        Err(error) if condition(&error).is_none() => return Err(changed(error.context(stale))),
        Err(error) => return Err(error.context(stale)),
    }
    drop(descriptor);
    let sheet = staging.join("sample_metadata.tsv");
    super::inputs::write_corr_sample_plan(
        &filtered,
        config,
        &sheet,
        Some(budget.output_bytes),
        fence,
    )?;
    Ok(Prepared {
        sheet,
        source: table.source().clone(),
        matrix,
        runs: None,
    })
}
