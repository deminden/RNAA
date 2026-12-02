//! Fixed-buffer input inspection and an exact borrowed model-output witness.
use super::super::{
    limits::Shape,
    matrix_input::{expression_plan, transform_memory},
};
use anyhow::{Context, Result};
use rnaa_analysis::design::{DesignContract, Purpose};
use rnaa_storage::Fence;
use rnaa_storage::{
    ManifestArtifact,
    error::{Condition, condition, tag},
    metadata::MetadataConfig,
    util::{ByteDigest, json_pretty_encoding_checked},
};
use std::path::Path;

// Allow sixteen f64 buffers of each shape for the design copy, thin
// bidiagonal workspace, singular vectors, and basis transpose. Per-axis
// vectors, the encoded model, and writer buffers are charged separately.
const DECOMPOSITION_BYTES_PER_CELL: u128 = 16 * size_of::<f64>() as u128;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdjustmentPlan {
    pub(crate) matrix: ManifestArtifact,
    pub(super) metadata: Option<ManifestArtifact>,
    pub(crate) shape: Shape,
    pub(super) model: Option<ByteDigest>,
    memory_bytes: u64,
    output_bytes: u64,
    pub(super) matrix_output_bytes: u64,
}
impl AdjustmentPlan {
    pub fn genes(&self) -> usize {
        self.shape.genes
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    pub fn model_output_bytes(&self) -> u64 {
        self.model.as_ref().map_or(0, |model| model.bytes)
    }
    pub fn matrix_output_bytes(&self) -> u64 {
        self.matrix_output_bytes
    }
    pub fn verify_metadata_witness(&self, inputs: &[ManifestArtifact]) -> Result<()> {
        if let Some(metadata) = &self.metadata
            && !inputs.contains(metadata)
        {
            return Err(Condition::InputChanged
                .with_message("adjustment metadata differs from its frozen analysis request"));
        }
        Ok(())
    }
    pub fn verify_matrix_witness(&self, expected: &ManifestArtifact) -> Result<()> {
        if &self.matrix != expected {
            return Err(Condition::InputChanged
                .with_message("adjustment matrix differs from its frozen analysis request"));
        }
        Ok(())
    }
    pub(super) fn verify_model(
        &self,
        model: Option<&DesignContract>,
        schema: &MetadataConfig,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let observed =
            model_encoding(model, schema, self.shape.samples, fence).map_err(|error| {
                if condition(&error) == Some(Condition::InvalidInput) {
                    tag(error, Condition::InputChanged)
                } else {
                    error
                }
            })?;
        if observed != self.model {
            return Err(
                Condition::InputChanged.with_message("adjustment model changed after admission")
            );
        }
        Ok(())
    }
    pub(super) fn verify_sources(&self, fence: &Fence<'_>) -> Result<()> {
        for input in std::iter::once(&self.matrix).chain(self.metadata.iter()) {
            input.require_current(
                fence,
                format_args!(
                    "adjustment input changed before publication: {}",
                    input.path
                ),
            )?;
        }
        Ok(())
    }
}

fn model_encoding(
    model: Option<&DesignContract>,
    schema: &MetadataConfig,
    samples: usize,
    fence: &Fence<'_>,
) -> Result<Option<ByteDigest>> {
    model
        .map(|model| {
            let columns = model.coefficient_names.len();
            if model.schema_version != 1
                || model.purpose != Purpose::Correlation
                || model.samples.len() != samples
                || model.matrix.len()
                    != samples
                        .checked_mul(columns)
                        .context("adjustment model shape overflow")?
                || model.rank != columns
                || samples.saturating_sub(columns) < 2
                || model.residual_degrees_of_freedom != samples.saturating_sub(columns)
                || (!model.offsets.is_empty() && model.offsets.len() != samples)
                || !model.contrasts.is_empty()
            {
                return Err(Condition::InvalidInput
                    .with_message("invalid frozen correlation adjustment model dimensions/rank"));
            }
            for chunk in model.matrix.chunks(8192) {
                fence.poll()?;
                if chunk.iter().any(|value| !value.is_finite()) {
                    return Err(Condition::InvalidInput
                        .with_message("adjustment design requires finite values"));
                }
            }
            for chunk in model.offsets.chunks(8192) {
                fence.poll()?;
                if chunk.iter().any(|value| *value != 0.0) {
                    return Err(Condition::InvalidInput.with_message(
                        "offset terms are not supported for linear residualization",
                    ));
                }
            }
            json_pretty_encoding_checked(&model.contract_view(schema), fence)
        })
        .transpose()
}

/// Inspect a witnessed source and estimate adjustment against the frozen design.
pub fn preflight_adjustment(
    matrix: &ManifestArtifact,
    samplesheet: &Path,
    model: Option<&DesignContract>,
    schema: &MetadataConfig,
    fence: &Fence<'_>,
) -> Result<AdjustmentPlan> {
    fence.poll()?;
    let shape = super::super::matrix_input::inspect(matrix, fence)?;
    if shape.genes == 0 || shape.samples < 2 {
        return Err(Condition::InvalidInput
            .with_message("adjustment requires nonempty genes and at least two samples"));
    }
    let encoding = model_encoding(model, schema, shape.samples, fence)?;
    let metadata = model
        .map(|_| ManifestArtifact::snapshot_checked("METADATA", samplesheet, fence))
        .transpose()?;
    let binary = expression_plan(shape, shape.genes as u128)?;
    let samples = shape.samples as u128;
    let coefficients = model.map_or(0, |model| model.coefficient_names.len()) as u128;
    let memory = [
        (samples * coefficients).checked_mul(DECOMPOSITION_BYTES_PER_CELL),
        (coefficients * coefficients).checked_mul(DECOMPOSITION_BYTES_PER_CELL),
        Some(u128::from(encoding.as_ref().map_or(0, |e| e.bytes)) * 32),
    ]
    .into_iter()
    .try_fold(
        transform_memory(shape, 512, binary, matrix.bytes)?,
        |bytes, term| bytes.checked_add(term?),
    )
    .context("adjustment memory estimate overflow")?;
    let output_bytes = binary
        .output_bytes
        .checked_add(encoding.as_ref().map_or(0, |model| model.bytes))
        .context("adjustment output exceeds byte accounting")?;
    Ok(AdjustmentPlan {
        memory_bytes: memory
            .try_into()
            .context("adjustment memory exceeds byte accounting")?,
        output_bytes,
        matrix: matrix.clone(),
        metadata,
        shape,
        model: encoding,
        matrix_output_bytes: binary.output_bytes,
    })
}
