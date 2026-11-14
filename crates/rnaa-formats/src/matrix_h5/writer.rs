use super::{CELL_WINDOW, MatrixKind, MatrixPlan, checkpoints::Checkpoints};
use anyhow::{Context, Result, bail};
use hdf5_pure::{
    Dataset, FileAccessProperties, FileBuilder, MaxExtent, MemoryStrategy, MetadataCacheConfig,
    SyncPolicy,
};
use std::{
    collections::BTreeSet,
    fs::File,
    path::{Path, PathBuf},
};

/// Own an unpublished staging path. No complete numerical matrix is buffered.
/// Rows/columns/annotations are published only after the exact cell count exists.
pub struct MatrixWriter {
    file: hdf5_pure::File,
    values: Dataset,
    path: PathBuf,
    plan: MatrixPlan,
    cells: u64,
    pending: Vec<u8>,
    limit: u64,
    poisoned: bool,
    checkpoints: Checkpoints,
}
impl MatrixWriter {
    pub fn create(
        path: &Path,
        plan: MatrixPlan,
        output_limit: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::create_with_file_check(path, plan, output_limit, &|_| Ok(()), check, false)
    }
    /// Validate the actual exclusively created output before its first header
    /// byte. Callers can bind filesystem admission to the opened descriptor.
    pub fn create_checked(
        path: &Path,
        plan: MatrixPlan,
        output_limit: u64,
        created: &impl Fn(&File) -> Result<()>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::create_with_file_check(path, plan, output_limit, created, check, true)
    }
    fn create_with_file_check(
        path: &Path,
        plan: MatrixPlan,
        output_limit: u64,
        created: &impl Fn(&File) -> Result<()>,
        check: &impl Fn() -> Result<()>,
        exclusive: bool,
    ) -> Result<Self> {
        check()?;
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
            bail!("matrix exceeds its reserved byte limit before creation");
        }
        let mut initial = FileBuilder::new();
        initial
            .create_dataset("rnaa_matrix_schema")
            .with_u32_data(&[1]);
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
        data.with_shape(&[0])
            .with_maxshape(&[MaxExtent::Unlimited])
            .with_chunks(&[CELL_WINDOW]);
        let output = if exclusive {
            File::options().write(true).create_new(true).open(path)?
        } else {
            File::create(path)?
        };
        created(&output)?;
        initial.finish_to(output)?;
        if exclusive {
            check()?;
        }
        let file = hdf5_pure::File::open_rw_with_options(
            path,
            FileAccessProperties::new()
                .with_memory_strategy(MemoryStrategy::Bounded)
                .with_metadata_cache(MetadataCacheConfig::new(2 * 1024 * 1024))
                .with_sync_policy(SyncPolicy::OnClose),
        )?;
        let values = file.dataset("values")?;
        Ok(Self {
            file,
            values,
            path: path.into(),
            plan,
            cells: 0,
            pending: Vec::with_capacity(CELL_WINDOW as usize * plan.kind.element_bytes() as usize),
            limit: plan.output_bytes,
            poisoned: false,
            checkpoints: Checkpoints::default(),
        })
    }
    pub fn push_u32(&mut self, values: &[u32], check: &impl Fn() -> Result<()>) -> Result<()> {
        let result = (|| {
            if self.plan.kind != MatrixKind::Counts {
                bail!("u32 values require a count matrix");
            }
            self.push(values, |v| v.to_le_bytes(), check)
        })();
        self.poisoned |= result.is_err();
        result
    }
    pub fn push_f64(&mut self, values: &[f64], check: &impl Fn() -> Result<()>) -> Result<()> {
        let result = (|| {
            if self.poisoned {
                bail!("matrix writer cannot continue after an earlier failure");
            }
            if values.is_empty() {
                check()?;
            }
            if self.plan.kind == MatrixKind::Counts {
                bail!("f64 values cannot replace exact count integers");
            }
            for frame in values.chunks(CELL_WINDOW as usize) {
                if self.plan.kind != MatrixKind::DenseCorrelation
                    && frame.iter().any(|v| !v.is_finite())
                {
                    bail!("expression matrix values must be finite");
                }
                self.push(frame, |v| v.to_le_bytes(), check)?;
            }
            Ok(())
        })();
        self.poisoned |= result.is_err();
        result
    }
    fn push<T, const WIDTH: usize>(
        &mut self,
        values: &[T],
        encode: impl Fn(&T) -> [u8; WIDTH],
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        if self.poisoned {
            bail!("matrix writer cannot continue after an earlier failure");
        }
        let total = self
            .cells
            .checked_add(values.len() as u64)
            .context("matrix cell count overflow")?;
        if total > self.plan.cells() {
            bail!("matrix received more values than its declared dimensions");
        }
        let capacity = CELL_WINDOW as usize * self.plan.kind.element_bytes() as usize;
        for frame in values.chunks(CELL_WINDOW as usize) {
            self.checkpoints
                .advance((frame.len() * WIDTH) as u64, check)?;
            for value in frame {
                self.pending.extend_from_slice(&encode(value));
                if self.pending.len() == capacity {
                    self.flush(check)?;
                }
            }
        }
        self.cells = total;
        Ok(())
    }
    fn room(&self, extra: u64) -> Result<()> {
        if std::fs::metadata(&self.path)?
            .len()
            .checked_add(extra)
            .is_none_or(|n| n > self.limit)
        {
            bail!("matrix output exceeds its reserved byte limit");
        }
        Ok(())
    }
    fn flush(&mut self, check: &impl Fn() -> Result<()>) -> Result<()> {
        if self.pending.is_empty() {
            return Ok(());
        }
        check()?;
        self.room(CELL_WINDOW * self.plan.kind.element_bytes() + self.plan.metadata_bytes)?;
        self.values.append_raw(&self.pending)?;
        self.pending.clear();
        check()
    }
    pub fn finish(
        mut self,
        rows: &[String],
        columns: &[String],
        annotations: Option<&[(&str, &str)]>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        check()?;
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
            let mut seen = BTreeSet::new();
            for (i, id) in ids.iter().enumerate() {
                if i.is_multiple_of(1024) {
                    check()?;
                }
                if id.trim().is_empty() || !seen.insert(id) {
                    bail!("matrix contains duplicate or empty axis IDs");
                }
            }
        }
        self.flush(check)?;
        self.room(
            label_bytes
                .checked_mul(3)
                .and_then(|n| n.checked_add(self.plan.metadata_bytes))
                .context("matrix label publication size overflow")?,
        )?;
        self.strings("rows", rows.iter().map(String::as_str), check)?;
        self.strings("columns", columns.iter().map(String::as_str), check)?;
        if let Some(annotations) = annotations {
            self.strings("symbols", annotations.iter().map(|a| a.0), check)?;
            self.strings("biotypes", annotations.iter().map(|a| a.1), check)?;
        }
        check()?;
        self.file.commit()?;
        drop(self.values);
        self.file.close()?;
        if std::fs::metadata(self.path)?.len() > self.limit {
            bail!("matrix output exceeded its reserved byte limit");
        }
        check()
    }
    fn strings<'a>(
        &self,
        name: &str,
        strings: impl Iterator<Item = &'a str>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        let mut offsets = vec![0_u64];
        let mut bytes = Vec::new();
        let mut unchecked = 0;
        for (i, string) in strings.enumerate() {
            if i.is_multiple_of(1024) {
                check()?;
            }
            for part in string.as_bytes().chunks(64 * 1024) {
                unchecked += part.len();
                if unchecked >= 64 * 1024 {
                    check()?;
                    unchecked = 0;
                }
                bytes.extend_from_slice(part);
            }
            offsets.push(bytes.len().try_into()?);
        }
        self.file
            .root()
            .create_dataset(&format!("{name}_offsets"), |data| {
                data.with_u64_data(&offsets);
            })?;
        self.file
            .root()
            .create_dataset(&format!("{name}_bytes"), |data| {
                data.with_u8_data(&bytes);
            })?;
        Ok(())
    }
}
