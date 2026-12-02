//! Authenticate a frozen DE model and revalidate current typed metadata without a fit.
use super::{AnalysisDescriptor, DeOptions, StageRequest};
use crate::corr::MetadataInputPlan;
use anyhow::{Context, Result, anyhow, bail};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig,
    error::{Condition, tag},
    generations::{GenerationHead, OutputGroup, VerifiedGenerationReuse},
};
use std::{collections::BTreeMap, path::Path};

/// Construction requires the expected bytes of a verified committed producer.
/// The caller admits descriptor and metadata decoding before creating this value,
/// and drops it before releasing that admission or waiting for another phase.
pub struct DeProducerDescriptor {
    stage: String,
    options: DeOptions,
    dependencies: BTreeMap<String, String>,
}
impl DeProducerDescriptor {
    pub fn read_catalog(db: &Database, head: &GenerationHead) -> Result<Self> {
        let request = db
            .scientific_request(&head.request_sha256)?
            .context("selected DE generation lacks a verified scientific request")?;
        if head.output_group != OutputGroup::De || request.stage != head.stage {
            return Err(Condition::InputChanged
                .with_message("DE model request differs from its committed generation"));
        }
        Self::from_request(request, |parameters| {
            serde_json::from_value(parameters).context("invalid recorded DE design")
        })
    }

    pub fn read_checked(
        verified: &VerifiedGenerationReuse,
        path: &Path,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let head = verified.head();
        if head.output_group != OutputGroup::De {
            bail!("DE descriptor requires a verified DE producer");
        }
        let witness = verified
            .file_witness(path)
            .context("DE descriptor is not in its committed producer")?;
        let (descriptor, digest) = Self::read_witness_checked(witness, maximum, fence)?;
        if descriptor.stage != head.stage || digest != head.request_sha256 {
            return Err(Condition::InputChanged
                .with_message("DE descriptor differs from its committed request"));
        }
        Ok(descriptor)
    }
    fn read_witness_checked(
        witness: &ManifestArtifact,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<(Self, String)> {
        if witness.bytes > maximum {
            return Err(tag(
                anyhow!("DE descriptor exceeds its admitted byte limit"),
                Condition::ResourceRefused,
            ));
        }
        let descriptor: AnalysisDescriptor<StageRequest<DeOptions>> =
            witness.read_required_json(fence).map_err(|error| {
                if error
                    .downcast_ref::<serde_json::Error>()
                    .is_some_and(serde_json::Error::is_data)
                {
                    tag(error, Condition::InputChanged)
                } else {
                    error
                }
            })?;
        let request = descriptor.request;
        if descriptor.schema_version != 1 || request.digest()? != descriptor.request_sha256 {
            return Err(Condition::InputChanged
                .with_message("DE descriptor differs from its committed request"));
        }
        Ok((Self::from_request(request, Ok)?, descriptor.request_sha256))
    }

    fn from_request<P>(
        request: StageRequest<P>,
        decode: impl FnOnce(P) -> Result<DeOptions>,
    ) -> Result<Self> {
        let options = decode(request.parameters)?;
        if request.schema_version != 1
            || !matches!(request.stage.as_str(), "normalize" | "deseq2")
            || request.algorithm_version != crate::deseq2::DE_ALGORITHM_VERSION
            || options.input_contract_version != 1
            || options.output_contract_version != 2
            || request.engines != super::de_engines()
            || !options.has_consistent_design()
        {
            return Err(Condition::InputChanged.with_message(
                "DE model request is stale or incompatible; rerun normalize or deseq2",
            ));
        }
        Ok(Self {
            stage: request.stage,
            options,
            dependencies: request.dependencies,
        })
    }
    pub fn samples(&self) -> &[String] {
        &self.options.samples
    }
    pub fn dependency(&self, name: &str) -> Option<&str> {
        self.dependencies.get(name).map(String::as_str)
    }
    /// Equal normalized source columns plus identical formula, engine, ordering
    /// and membership imply the same previously validated deterministic model.
    /// Resolve today's schema (including missing values, levels and references)
    /// and replication rule; never accept equality of raw paths alone.
    pub fn matches_metadata_checked(
        &self,
        input: &MetadataInputPlan,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        Ok(self
            .options
            .current_sample_plan(input, config, fence)?
            .is_some())
    }
}

#[cfg(test)]
mod tests;
