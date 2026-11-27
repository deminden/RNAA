//! Rebuild local DE metadata around reused science without fitting the model again.
use super::{AnalysisRequest, DeOptions};
use crate::corr::MetadataInputPlan;
use crate::sample_plan::SamplePlan;
use anyhow::Result;
use rnaa_storage::{Fence, ProjectConfig, error::Condition};
use std::path::Path;

impl AnalysisRequest<DeOptions> {
    /// Write into a new unpublished generation. The caller holds the metadata
    /// plan's memory allowance through the returned SamplePlan's lifetime, plus
    /// the request/JSON allowance, and reserves both files' future disk writes.
    /// `maximum` caps each file; full generation publication remains the caller's.
    pub fn write_reused_metadata_checked(
        &self,
        input: &MetadataInputPlan,
        config: &ProjectConfig,
        directory: &Path,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<SamplePlan> {
        fence.poll()?;
        let sheets = self
            .inputs
            .iter()
            .filter(|source| source.kind == "SAMPLESHEET");
        let mismatch = || {
            Condition::InputChanged
                .with_message("DE metadata plan differs from the frozen samplesheet")
        };
        let expected = rnaa_runtime::at_most_one(sheets, mismatch)?.ok_or_else(|| {
            Condition::InvalidInput.with_message("DE request lacks its frozen samplesheet")
        })?;
        let actual = input.source();
        if !actual.same_file_identity(expected) {
            return Err(mismatch());
        }
        let options = &self.request.parameters;
        if !options.has_consistent_design() {
            return Err(Condition::InputChanged
                .with_message("current DE settings differ from the frozen scientific request"));
        }
        let plan = options
            .current_sample_plan(input, config, fence)?
            .ok_or_else(|| {
                Condition::InputChanged.with_message(
                    "current DE settings or metadata differ from the frozen scientific request",
                )
            })?;
        fence.poll()?;
        // The scientific contract already contains the verified deterministic
        // numerical design. Only today's schema observation is projected here.
        rnaa_storage::util::write_json_pretty_fenced(
            &directory.join("model_design.json"),
            &options.design_contract.contract_view(&config.metadata),
            Some(maximum),
            fence,
        )?;
        plan.write_sheet_checked(&directory.join("sample_metadata.tsv"), Some(maximum), fence)?;
        expected.require_current(
            fence,
            "DE metadata changed during reused-output preparation",
        )?;
        Ok(plan)
    }
}

#[cfg(test)]
mod tests;
