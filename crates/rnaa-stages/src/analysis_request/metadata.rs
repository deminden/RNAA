//! Typed model/membership projection; raw tables remain immutable witnesses.
use super::{AnalysisRequest, DeOptions};
use crate::corr::MetadataInputPlan;
use crate::sample_plan::SamplePlan;
use anyhow::{Context, Result};
use rnaa_analysis::design::{DesignFit, PreparedDesign};
use rnaa_storage::{
    ContrastSpec, Fence, ProjectConfig, error::Condition, metadata::FrozenMetadata,
};
use std::path::Path;

pub(super) fn prepare_de(
    input: &MetadataInputPlan,
    design: &str,
    contrasts: &[ContrastSpec],
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<(SamplePlan, PreparedDesign)> {
    let plan = input.sample_plan_checked(design, contrasts, &config.metadata, fence)?;
    let (headers, rows) = plan.model_table_checked(fence)?;
    let prepared = PreparedDesign::prepare(
        &headers,
        &rows,
        &plan.sample_ids(),
        design,
        &config.metadata,
        DesignFit::DifferentialExpression(contrasts),
        fence,
    )?;
    Ok((plan, prepared))
}

impl DeOptions {
    pub(super) fn has_consistent_design(&self) -> bool {
        let design = &self.design_contract;
        design.schema_version == 1
            && design.purpose == rnaa_analysis::design::Purpose::DifferentialExpression
            && design.formula == self.design
            && design.samples == self.samples
    }

    /// Validate normalized model values and membership without rebuilding the fit.
    pub(super) fn current_sample_plan(
        &self,
        input: &MetadataInputPlan,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<Option<SamplePlan>> {
        if !self.matches_settings(&config.deseq2) {
            return Ok(None);
        }
        let plan =
            input.sample_plan_checked(&self.design, &self.contrasts, &config.metadata, fence)?;
        if plan.membership() != self.sample_plan || plan.sample_ids() != self.samples {
            return Ok(None);
        }
        let (headers, rows) = plan.model_table_checked(fence)?;
        let metadata = FrozenMetadata::resolve(&headers, &rows, &self.design, &config.metadata)?;
        fence.poll()?;
        if metadata.columns != self.design_contract.metadata.columns {
            return Ok(None);
        }
        rnaa_analysis::design::validate_replication_checked(
            &self.design_contract.contrasts,
            &config.metadata,
            fence,
        )?;
        Ok(Some(plan))
    }
}

pub(super) fn scientific_inputs(
    inputs: &[rnaa_storage::ManifestArtifact],
) -> Vec<rnaa_storage::fingerprint::InputIdentity> {
    inputs
        .iter()
        .filter(|input| !metadata_role(&input.kind))
        .map(rnaa_storage::fingerprint::InputIdentity::from)
        .collect()
}

fn metadata_role(role: &str) -> bool {
    matches!(role, "SAMPLESHEET" | "METADATA" | "SAMPLESHEET_SOURCE")
        || role.starts_with("QUANT_PROVENANCE:")
}

impl<P> AnalysisRequest<P> {
    /// Retain current-attempt evidence without rewriting the reused generation.
    pub fn retain_metadata_witnesses_checked(
        &self,
        root: &Path,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Vec<rnaa_storage::ManifestArtifact>> {
        let mut retained = Vec::new();
        let mut bytes = 0_u64;
        for source in self
            .inputs
            .iter()
            .filter(|input| metadata_role(&input.kind))
        {
            bytes = bytes
                .checked_add(source.bytes)
                .context("metadata observation total overflow")?;
            if maximum.is_some_and(|maximum| bytes > maximum) {
                return Err(Condition::ResourceRefused
                    .with_message("metadata observations exceed their admitted byte limit"));
            }
            let dir = root.join(&source.checksum).join(&source.kind);
            std::fs::create_dir_all(&dir)?;
            let path = dir.join(
                Path::new(&source.path)
                    .file_name()
                    .context("metadata witness has no file name")?,
            );
            let at = |path: &Path| source.at_path(path);
            if !path.exists() {
                let mut staged = tempfile::NamedTempFile::new_in(&dir)?;
                source.copy_into(staged.as_file_mut(), fence)?;
                at(staged.path())
                    .require_current(fence, "metadata changed while retaining reuse evidence")?;
                rnaa_storage::filesystem::sync_ordered(staged.as_file())?;
                fence.check_now()?;
                if let Err(error) = staged.persist_noclobber(&path)
                    && error.error.kind() != std::io::ErrorKind::AlreadyExists
                {
                    return Err(error.into());
                }
                #[cfg(unix)]
                rnaa_storage::filesystem::sync_ordered(&std::fs::File::open(&dir)?)?;
            }
            let witness = at(&path);
            witness.require_current(
                fence,
                format_args!(
                    "retained metadata observation is corrupt: {}",
                    path.display()
                ),
            )?;
            retained.push(witness);
        }
        for source in self
            .inputs
            .iter()
            .filter(|input| metadata_role(&input.kind))
        {
            source.require_current(fence, "metadata changed while retaining reuse evidence")?;
        }
        Ok(retained)
    }
}

#[cfg(test)]
mod tests;
