//! Authenticate a frozen DE model and revalidate current typed metadata without a fit.
use super::{DeOptions, StageRequest};
use crate::{corr::MetadataInputPlan, design::Purpose};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact, ProjectConfig,
    generations::{OutputGroup, VerifiedGenerationReuse},
    metadata::FrozenMetadata,
};
use serde::Deserialize;
use std::{collections::BTreeMap, io::BufReader, path::Path};

#[derive(Deserialize)]
struct Descriptor {
    schema_version: u32,
    request_sha256: String,
    request: StageRequest<DeOptions>,
}

/// Construction requires the expected bytes of a verified committed producer.
/// The caller admits descriptor and metadata decoding before creating this value,
/// and drops it before releasing that admission or waiting for another phase.
pub struct DeProducerDescriptor {
    request: StageRequest<DeOptions>,
}
impl DeProducerDescriptor {
    pub fn read_checked(
        verified: &VerifiedGenerationReuse,
        path: &Path,
        maximum: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let head = verified.head();
        if head.output_group != OutputGroup::De {
            bail!("DE descriptor requires a verified DE producer");
        }
        let witness = verified
            .file_witness(path)
            .context("DE descriptor is not in its committed producer")?;
        let descriptor = Self::read_witness_checked(witness, maximum, check)?;
        if descriptor.request.stage != head.stage
            || descriptor.request.digest()? != head.request_sha256
        {
            bail!("DE descriptor differs from its committed request");
        }
        Ok(descriptor)
    }
    fn read_witness_checked(
        witness: &ManifestArtifact,
        maximum: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        if witness.bytes > maximum {
            bail!("DE descriptor exceeds its admitted byte limit");
        }
        let mut reader = BufReader::with_capacity(64 * 1024, witness.reader_checked(check)?);
        let descriptor: Descriptor = serde_json::from_reader(&mut reader)?;
        reader.into_inner().finish()?;
        let request = descriptor.request;
        let engines = BTreeMap::from([
            ("rsdeseq2".into(), crate::engines::RSDESEQ2.into()),
            (
                "dependency_lock".into(),
                crate::engines::DEPENDENCY_LOCK_SHA256.into(),
            ),
        ]);
        if descriptor.schema_version != 1
            || request.schema_version != 1
            || request.digest()? != descriptor.request_sha256
            || !matches!(request.stage.as_str(), "normalize" | "deseq2")
            || request.algorithm_version != crate::deseq2::DE_ALGORITHM_VERSION
            || request.parameters.input_contract_version != 1
            || request.parameters.output_contract_version != 1
            || request.engines != engines
            || request.parameters.design_contract.schema_version != 1
            || request.parameters.design_contract.purpose != Purpose::DifferentialExpression
            || request.parameters.design_contract.formula != request.parameters.design
            || request.parameters.design_contract.samples != request.parameters.samples
        {
            bail!(
                "DE model descriptor is stale or incompatible; rerun normalize or deseq2 before correlation"
            );
        }
        Ok(Self { request })
    }
    pub fn samples(&self) -> &[String] {
        &self.request.parameters.samples
    }
    pub fn dependency(&self, name: &str) -> Option<&str> {
        self.request.dependencies.get(name).map(String::as_str)
    }
    /// Equal normalized source columns plus identical formula, engine, ordering
    /// and membership imply the same previously validated deterministic model.
    /// Resolve today's schema (including missing values, levels and references)
    /// and replication rule; never accept equality of raw paths alone.
    pub fn matches_metadata_checked(
        &self,
        input: &MetadataInputPlan,
        config: &ProjectConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<bool> {
        let options = &self.request.parameters;
        if options.design != config.deseq2.design
            || options.transform != config.deseq2.transform
            || options.counts_from_abundance != config.deseq2.counts_from_abundance
        {
            return Ok(false);
        }
        let plan = input.sample_plan_checked(
            &options.design,
            &options.contrasts,
            &config.metadata,
            check,
        )?;
        if plan.membership() != options.sample_plan || plan.sample_ids() != options.samples {
            return Ok(false);
        }
        let (headers, rows) = plan.model_table_checked(check)?;
        let metadata = FrozenMetadata::resolve(&headers, &rows, &options.design, &config.metadata)?;
        check()?;
        if metadata.columns != options.design_contract.columns {
            return Ok(false);
        }
        crate::design::validate_replication_checked(
            &options.design_contract.contrasts,
            &config.metadata,
            check,
        )?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests;
