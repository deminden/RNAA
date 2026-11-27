use super::{CELL_WINDOW, MatrixKind, MatrixPlan};
use crate::{
    chunked_h5::{ChunkOutput, extendible_chunks},
    matrix::validate_unique_ids,
};
use anyhow::{Context, Result, bail};
use hdf5_pure::FileBuilder;
use rnaa_runtime::{Fence, error::Condition};
use std::path::Path;

/// Own an unpublished staging path. No complete numerical matrix is buffered.
/// Rows/columns/annotations are published only after the exact cell count exists.
pub struct MatrixWriter {
    output: ChunkOutput,
    plan: MatrixPlan,
    cells: u64,
    poisoned: bool,
}
impl MatrixWriter {
    pub fn create(
        path: &Path,
        plan: MatrixPlan,
        output_limit: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        let canonical = MatrixPlan::new(
            plan.rows,
            plan.columns,
            plan.kind,
            plan.annotated,
            plan.label_bytes,
        )?;
        if canonical.output_bytes != plan.output_bytes
            || canonical.metadata_bytes != plan.metadata_bytes
        {
            bail!("matrix plan changed after its growth bounds were calculated");
        }
        if plan.output_bytes > output_limit {
            return Err(Condition::ResourceRefused
                .with_message("matrix exceeds its reserved byte limit before creation"));
        }
        let mut initial = FileBuilder::new();
        initial
            .create_dataset("rnaa_matrix_schema")
            .with_u32_data(&[1 + u32::from(plan.deflate)]);
        initial
            .create_dataset("kind")
            .with_u32_data(&[plan.kind.tag()]);
        initial
            .create_dataset("dimensions")
            .with_u64_data(&[plan.rows, plan.columns]);
        initial
            .create_dataset("annotations")
            .with_u32_data(&[u32::from(plan.annotated)]);
        let data = initial.create_dataset("values");
        if plan.kind == MatrixKind::Counts {
            data.with_u32_data(&[]);
        } else {
            data.with_f64_data(&[]);
        }
        extendible_chunks(data, CELL_WINDOW, plan.deflate);
        let output = ChunkOutput::create(
            path,
            initial,
            2 * 1024 * 1024,
            ("values", (CELL_WINDOW * plan.kind.element_bytes()) as usize),
            plan.output_bytes,
            plan.chunk_output_bytes() + plan.metadata_bytes,
            "matrix",
        )?;
        Ok(Self {
            output,
            plan,
            cells: 0,
            poisoned: false,
        })
    }
    pub fn push_u32(&mut self, values: &[u32], fence: &Fence<'_>) -> Result<()> {
        self.push(values, |v| Ok(v.to_le_bytes()), fence)
    }
    pub fn push_f64(&mut self, values: &[f64], fence: &Fence<'_>) -> Result<()> {
        let require_finite = self.plan.kind != MatrixKind::DenseCorrelation;
        self.push(
            values,
            |v| {
                if require_finite && !v.is_finite() {
                    bail!("expression matrix values must be finite");
                }
                Ok(v.to_le_bytes())
            },
            fence,
        )
    }
    fn push<T, const WIDTH: usize>(
        &mut self,
        values: &[T],
        encode: impl Fn(&T) -> Result<[u8; WIDTH]>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let result = (|| {
            if self.poisoned {
                bail!("matrix writer cannot continue after an earlier failure");
            }
            if values.is_empty() {
                fence.check()?;
            }
            if self.plan.kind.element_bytes() != WIDTH as u64 {
                bail!("numerical value type differs from the matrix kind");
            }
            let total = self
                .cells
                .checked_add(values.len() as u64)
                .context("matrix cell count overflow")?;
            if total > self.plan.cells() {
                bail!("matrix received more values than its declared dimensions");
            }
            for frame in values.chunks(CELL_WINDOW as usize) {
                fence.check()?;
                for value in frame {
                    self.output.append(&encode(value)?, fence)?;
                }
            }
            self.cells = total;
            Ok(())
        })();
        self.poisoned |= result.is_err();
        result
    }
    pub fn finish(
        mut self,
        rows: &[String],
        columns: &[String],
        annotations: Option<&[(&str, &str)]>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        fence.poll()?;
        if self.poisoned
            || self.cells != self.plan.cells()
            || rows.len() as u64 != self.plan.rows
            || columns.len() as u64 != self.plan.columns
            || annotations.is_some() != self.plan.annotated
            || (self.plan.kind == MatrixKind::DenseCorrelation && rows != columns)
        {
            bail!("matrix axes, annotations or values differ from its planned shape");
        }
        let label_bytes = MatrixPlan::labels_size(rows, columns, annotations)?;
        if label_bytes > self.plan.label_bytes {
            bail!("matrix labels exceed their planned size");
        }
        for ids in [rows, columns] {
            validate_unique_ids(
                ids.iter().map(String::as_str),
                || anyhow::anyhow!("matrix contains duplicate or empty axis IDs"),
                fence,
            )?;
        }
        self.output.flush_chunk(fence)?;
        self.output.reserve(
            label_bytes
                .checked_mul(3)
                .and_then(|n| n.checked_add(self.plan.metadata_bytes))
                .context("matrix label publication size overflow")?,
        )?;
        self.strings("rows", rows.iter().map(String::as_str), fence)?;
        self.strings("columns", columns.iter().map(String::as_str), fence)?;
        if let Some(annotations) = annotations {
            self.strings("symbols", annotations.iter().map(|a| a.0), fence)?;
            self.strings("biotypes", annotations.iter().map(|a| a.1), fence)?;
        }
        fence.check_now()?;
        self.output.file.commit()?;
        self.output.close()?;
        fence.poll()
    }
    fn strings<'a>(
        &self,
        name: &str,
        strings: impl Iterator<Item = &'a str>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let (offsets, bytes) = crate::hdf_output::encode_strings(strings.map(Ok), fence)?;
        fence.poll()?;
        let root = self.output.file.root();
        root.create_dataset(&format!("{name}_offsets"), |data| {
            data.with_u64_data(&offsets);
        })?;
        root.create_dataset(&format!("{name}_bytes"), |data| {
            data.with_u8_data(&bytes);
        })?;
        fence.poll()
    }
}
