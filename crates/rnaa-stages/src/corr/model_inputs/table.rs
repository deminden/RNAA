//! Bounded run metadata and custom matrix headers before cohort preparation.
use super::{plan, read};
use crate::corr::CorrelationInput;
use crate::corr::limits::{BoundedMatrixReader, Shape, ShapeInspector, capture_table_shape};
use crate::corr::matrix_input::capture_shape;
use crate::sample_plan::SamplePlan;
use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    Fence, ManifestArtifact, RunRecord,
    cohorts::BiologicalSample,
    error::{Condition, tag},
    metadata::MetadataConfig,
    util::{HashingWriter, OutputBudget, publish_file},
};
use std::{
    io::{self, Read, Write},
    path::Path,
};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct MetadataInputPlan {
    source: ManifestArtifact,
    shape: Shape,
    memory_bytes: u64,
    output_bytes: u64,
}
impl MetadataInputPlan {
    pub fn capture_checked(path: &Path, maximum: Option<u64>, fence: &Fence<'_>) -> Result<Self> {
        let bytes = std::fs::metadata(path)?.len();
        if maximum.is_some_and(|maximum| bytes > maximum) {
            return Err(tag(
                anyhow!("metadata input exceeds its admitted encoded-byte limit"),
                Condition::ResourceRefused,
            ));
        }
        let (source, shape) = capture_table_shape("SAMPLESHEET_SOURCE", path, Some(bytes), fence)?;
        Self::from_shape(source, shape)
    }

    /// Inspect and authenticate an atomic TSV output as it is encoded.
    pub fn publish_table(
        path: &Path,
        maximum: Option<u64>,
        fence: &Fence<'_>,
        encode: impl FnOnce(&mut dyn Write) -> Result<()>,
    ) -> Result<Self> {
        let budget = OutputBudget::new(maximum.unwrap_or(u64::MAX), "filtered sample metadata");
        publish_file(
            path,
            |staged| {
                let mut output = HashingWriter::new(staged.as_file_mut());
                let mut shape = ShapeInspector::table();
                let inspected = InspectedOutput {
                    output: &mut output,
                    shape: &mut shape,
                };
                encode(&mut budget.writer_fenced(inspected, fence))?;
                let (_, digest) = output.finish();
                Self::from_shape(
                    ManifestArtifact::from_digest("SAMPLESHEET_SOURCE", path, digest),
                    shape.finish()?,
                )
            },
            fence,
        )
    }

    fn from_shape(source: ManifestArtifact, shape: Shape) -> Result<Self> {
        let rows = shape.genes as u128;
        let columns = shape.samples as u128 + 1;
        let memory_bytes = table_memory(source.bytes.into(), shape)?;
        // Numeric normalization may expand short exponent notation to a
        // decimal string over 300 bytes. Both filtered and grouped tables can
        // coexist; source-size multiples alone do not bound those writes.
        let output_bytes = (source.bytes as u128)
            .checked_mul(16)
            .and_then(|n| n.checked_add(rows.checked_mul(columns)?.checked_mul(768)?))
            .and_then(|n| n.checked_add(shape.header_bytes.checked_mul(4)?))
            .context("metadata output estimate overflow")?
            .try_into()
            .context("metadata output exceeds byte accounting")?;
        Ok(Self {
            source,
            shape,
            memory_bytes,
            output_bytes,
        })
    }
    pub fn source(&self) -> &ManifestArtifact {
        &self.source
    }
    /// Reuse the bounds for a copy whose bytes will be checked by the reader.
    pub fn for_copy(&self, target: &ManifestArtifact) -> Result<Self> {
        if !self.source.same_content(target) {
            return Err(Condition::InputChanged
                .with_message("metadata copy differs from its admitted input"));
        }
        Ok(Self {
            source: target.with_kind("SAMPLESHEET_SOURCE"),
            ..self.clone()
        })
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    /// Bound both the original and the selected sheet with its two catalog identity columns.
    pub fn selected_memory_bytes(&self, runs: &[RunRecord], fence: &Fence<'_>) -> Result<u64> {
        let headers = ("biological_sample_id".len() + "identity_source".len()) as u128;
        // TSV re-encoding can double embedded quotes and surround fields with
        // quotes. Allow two new separators and two pairs of quotes per row.
        let mut bytes = u128::from(self.source.bytes) * 4 + headers * 2 + 6;
        let mut largest = 0;
        for run in runs {
            fence.poll()?;
            let sample = BiologicalSample::for_run(run)?;
            let fields = sample.id.len() as u128 + sample.source.as_str().len() as u128;
            bytes = bytes
                .checked_add(fields * 2 + 6)
                .context("selected metadata byte estimate overflow")?;
            largest = largest.max(fields);
        }
        let shape = Shape {
            samples: self
                .shape
                .samples
                .checked_add(2)
                .context("metadata columns overflow")?,
            header_bytes: self.shape.header_bytes + headers,
            max_record_bytes: self.shape.max_record_bytes + largest,
            ..self.shape
        };
        Ok(table_memory(bytes, shape)?.max(self.memory_bytes()))
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    /// The caller holds memory_bytes() through the returned value's lifetime.
    /// Shape checks run before CSV grows fields; digest checks bind consumed data.
    pub fn with_reader_checked<T>(
        &self,
        fence: &Fence<'_>,
        read: impl FnOnce(&mut dyn Read) -> Result<T>,
    ) -> Result<T> {
        let mut reader = BoundedMatrixReader::new(
            self.source.reader_checked(fence)?,
            self.shape,
            "correlation model metadata",
        );
        let output = read(&mut reader)?;
        reader.into_inner().finish()?;
        fence.poll()?;
        Ok(output)
    }
    pub fn sample_plan_checked(
        &self,
        formula: &str,
        contrasts: &[rnaa_storage::ContrastSpec],
        schema: &MetadataConfig,
        fence: &Fence<'_>,
    ) -> Result<SamplePlan> {
        self.with_reader_checked(fence, |reader| {
            SamplePlan::from_reader_with_metadata_checked(reader, formula, contrasts, schema, fence)
        })
    }
}

fn table_memory(bytes: u128, shape: Shape) -> Result<u64> {
    // Account for decoded and pooled values, expanded numeric cells, column
    // names repeated per row, and the parser's current record.
    let rows = shape.genes as u128;
    let columns = shape.samples as u128 + 1;
    let estimate = || {
        (512 * 1024_u128)
            .checked_add(bytes.checked_mul(6)?)?
            .checked_add(rows.checked_mul(columns)?.checked_mul(2048)?)?
            .checked_add(rows.checked_mul(shape.header_bytes)?.checked_mul(16)?)?
            .checked_add(shape.max_record_bytes.checked_mul(16)?)
    };
    estimate()
        .context("metadata preparation estimate overflow")?
        .try_into()
        .context("metadata preparation exceeds byte accounting")
}

struct InspectedOutput<'a, W> {
    output: W,
    shape: &'a mut ShapeInspector,
}
impl<W: Write> Write for InspectedOutput<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let count = self.output.write(bytes)?;
        self.shape.push(&bytes[..count]).map_err(io::Error::other)?;
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.output.flush()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct CorrelationHeaderPlan {
    source: ManifestArtifact,
    shape: Shape,
    memory_bytes: u64,
}
impl CorrelationHeaderPlan {
    pub fn capture_checked<'a>(
        matrix: impl Into<CorrelationInput<'a>>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let (source, shape) = capture_shape(matrix.into(), "MATRIX", true, fence)?;
        let memory_bytes = plan::header_memory(shape, &source)?;
        Ok(Self {
            source,
            shape,
            memory_bytes,
        })
    }
    pub fn source(&self) -> &ManifestArtifact {
        &self.source
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn sample_count(&self) -> u64 {
        self.shape.samples as u64
    }
    pub fn samples(&self, maximum_bytes: u64, fence: &Fence<'_>) -> Result<Vec<String>> {
        let estimated = self.memory_bytes();
        if estimated > maximum_bytes {
            return Err(Condition::ResourceRefused.with_message(format!(
                "correlation matrix header estimate {estimated} bytes exceeds its {maximum_bytes} byte allowance"
            )));
        }
        read::read_samples(&self.source, self.shape, fence)
    }
}

#[cfg(test)]
mod tests;
