//! Authenticate the selected DE producer and prepare its consumer's current metadata.
use anyhow::{Context, Result, bail};
use rnaa_core::{Database, ManifestArtifact, generations::OutputGroup, references::ReferenceScope};
use rnaa_stages::{analysis_request::DeProducerDescriptor, corr::MetadataInputPlan};
use std::{collections::BTreeSet, path::PathBuf};

pub(super) struct Budget {
    pub json_bytes: u64,
    pub table_memory_bytes: u64,
    pub output_bytes: u64,
}
/// Prepare the producer's metadata for `inputs`, reading the catalog through
/// `db` (which may carry tighter inspection limits than `inputs.db`).
pub(super) fn prepare(
    inputs: &super::corr_metadata::Inputs<'_>,
    db: &Database,
    table: &MetadataInputPlan,
    budget: &Budget,
) -> Result<(PathBuf, ManifestArtifact, ManifestArtifact)> {
    let super::corr_metadata::Inputs {
        paths,
        config,
        eligibility,
        reference_guard: reference,
        reference: reference_bundle,
        runs,
        staging,
        ..
    } = *inputs;
    let check = || db.check_job();
    let head = db
        .generation_head(OutputGroup::De, db.project_id())?
        .context("missing committed DE producer; rerun normalize or deseq2")?;
    let producer_paths = head.paths(paths)?;
    let directory = producer_paths.de_project_dir(db.project_id());
    if directory != paths.de_project_dir(db.project_id()) {
        bail!(
            "selected DE producer changed while preparing correlation; retry with the current matrix"
        );
    }
    let verified = db.prepare_generation_reuse(&head)?
        .context("current DE generation failed integrity verification; rerun deseq2 or normalize before correlation")?;
    let descriptor = DeProducerDescriptor::read_checked(
        &verified,
        &directory.join("rnaa_deseq2_request.json"),
        budget.json_bytes,
        &check,
    )?;
    if descriptor.dependency("reference")
        != Some(reference.fingerprint(ReferenceScope::Analysis)?.as_str())
    {
        bail!("DE matrix reference is stale; rerun normalize or deseq2 before correlation");
    }
    let admitted =
        super::inputs::validate_deseq2_quant_inputs(db, paths, config, reference_bundle, runs)?;
    if admitted.len() != runs.len() {
        bail!(
            "DE count dependencies are stale; recover/recompute quantification and DE before correlation"
        );
    }
    let samples = descriptor
        .samples()
        .iter()
        .cloned()
        .collect::<BTreeSet<_>>();
    let expected = db
        .list_active_runs()?
        .iter()
        .filter(|run| eligibility.eligible.contains(&run.run_accession))
        .map(|run| Ok(rnaa_core::cohorts::BiologicalSample::for_run(run)?.id))
        .collect::<Result<BTreeSet<_>>>()?;
    if descriptor.dependency("eligibility") != Some(eligibility.digest()?.as_str())
        || samples != expected
    {
        bail!(
            "DE matrix cohort or QC policy is stale; rerun normalize or deseq2 before correlation"
        );
    }
    let mut matrix = verified
        .file_witness(&directory.join("vst.h5"))
        .context("selected DE matrix is missing from its committed producer")?
        .clone();
    matrix.kind = "MATRIX".into();
    let filtered = staging.join("samplesheet_quantified.tsv");
    let source = super::inputs::write_filtered_deseq2_samplesheet_planned(
        table,
        runs,
        &filtered,
        budget.output_bytes,
        &check,
    )?;
    let filtered =
        MetadataInputPlan::capture_checked(&filtered, Some(budget.output_bytes), &check)?;
    if filtered.memory_bytes() > budget.table_memory_bytes {
        bail!("filtered producer metadata exceeds its admitted decoded-memory allowance");
    }
    let stale = "DE metadata is stale; DE model settings or metadata schema are stale or invalid; rerun normalize or deseq2 before correlation";
    if !descriptor
        .matches_metadata_checked(&filtered, config, &check)
        .context(stale)?
    {
        bail!("{stale}");
    }
    drop(descriptor);
    let plan = filtered.sample_plan_checked(
        if config.corr.adjust == "none" {
            "~ 1"
        } else {
            &config.corr.model
        },
        &[],
        &config.metadata,
        &check,
    )?;
    let sheet = staging.join("sample_metadata.tsv");
    let remaining = budget
        .output_bytes
        .checked_sub(filtered.source().bytes)
        .context("metadata output exceeded its admitted byte limit")?;
    plan.write_sheet_checked(&sheet, Some(remaining), &check)?;
    if !source.matches_file_checked(&check)? || !matrix.matches_file_checked(&check)? {
        bail!("correlation metadata or producer matrix changed during preparation");
    }
    Ok((sheet, source, matrix))
}
