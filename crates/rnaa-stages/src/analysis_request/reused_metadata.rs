//! Rebuild local DE metadata around reused science without fitting the model again.
use super::{AnalysisRequest, DeOptions};
use crate::corr::MetadataInputPlan;
use anyhow::{Result, bail};
use rnaa_core::{ProjectConfig, metadata::FrozenMetadata, sample_plan::SamplePlan};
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
        check: &impl Fn() -> Result<()>,
    ) -> Result<SamplePlan> {
        check()?;
        let mut sheets = self
            .inputs
            .iter()
            .filter(|source| source.kind == "SAMPLESHEET");
        let expected = sheets
            .next()
            .ok_or_else(|| anyhow::anyhow!("DE request lacks its frozen samplesheet"))?;
        let actual = input.source();
        if sheets.next().is_some()
            || actual.path != expected.path
            || actual.bytes != expected.bytes
            || actual.checksum_type != expected.checksum_type
            || actual.checksum != expected.checksum
        {
            bail!("DE metadata plan differs from the frozen samplesheet");
        }
        let options = &self.request.parameters;
        if config.deseq2.design != options.design
            || config.deseq2.transform != options.transform
            || config.deseq2.counts_from_abundance != options.counts_from_abundance
            || options.design_contract.formula != options.design
            || options.design_contract.schema_version != 1
            || options.design_contract.purpose != crate::design::Purpose::DifferentialExpression
            || options.design_contract.samples != options.samples
        {
            bail!("current DE settings differ from the frozen scientific request");
        }
        let plan = input.sample_plan_checked(
            &options.design,
            &options.contrasts,
            &config.metadata,
            check,
        )?;
        if plan.membership() != options.sample_plan || plan.sample_ids() != options.samples {
            bail!("current DE sample membership differs from the frozen scientific request");
        }
        let (headers, rows) = plan.model_table_checked(check)?;
        let metadata = FrozenMetadata::resolve(&headers, &rows, &options.design, &config.metadata)?;
        if metadata.columns != options.design_contract.columns {
            bail!("current DE model values differ from the frozen scientific request");
        }
        crate::design::validate_replication_checked(
            &options.design_contract.contrasts,
            &config.metadata,
            check,
        )?;
        drop(metadata);
        drop(rows);
        drop(headers);
        check()?;
        // The scientific contract already contains the verified deterministic
        // numerical design. Only today's schema observation is projected here.
        rnaa_core::util::write_json_pretty_checked(
            &directory.join("model_design.json"),
            &options.design_contract.contract_view(&config.metadata),
            Some(maximum),
            check,
        )?;
        plan.write_sheet_checked(&directory.join("sample_metadata.tsv"), Some(maximum), check)?;
        if !expected.matches_file_checked(check)? {
            bail!("DE metadata changed during reused-output preparation");
        }
        Ok(plan)
    }
}

#[cfg(test)]
mod tests;
