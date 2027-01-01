use super::{CELL_WINDOW, MatrixKind};
use crate::{
    chunked_h5::{ChunkLayout, ChunkSpan},
    delimited::Tables,
    hdf_source::{self, HdfSource, ReadMode, dataset, float, integer, scalar},
    hdf_strings::StringArray,
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, FilterId, Source};
use rnaa_runtime::{Fence, error::Condition};
use std::{
    fs::{File, Metadata},
    io::Write,
    sync::Mutex,
};

const READ_CELL_WINDOW: u64 = hdf_source::MAX_RAW_READ as u64 / 8;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MatrixShape {
    pub rows: u64,
    pub columns: u64,
    pub kind: MatrixKind,
    pub annotated: bool,
    pub row_id_bytes: u64,
    pub column_id_bytes: u64,
    pub max_row_id_bytes: u64,
    pub max_column_id_bytes: u64,
}

/// Resource bounds derived from the validated dimensions and label offsets.
pub struct MatrixProjection {
    pub shape: MatrixShape,
    pub memory_bytes: u64,
    pub output_bytes: u64,
    pub logical_bytes: u64,
}

impl MatrixProjection {
    pub const INSPECTION_MEMORY: u64 = 1024 * 1024;

    /// Inspect authenticated metadata without walking the numerical chunk index.
    pub fn from_verified_file(
        file: File,
        observed: &Metadata,
        anndata: bool,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let (file, source) = hdf_source::open(file, Some(observed), ReadMode::Projection, fence)?;
        let MatrixLayout {
            shape,
            rows,
            columns,
            annotations,
            ..
        } = MatrixLayout::read(&file, &source, fence)?;
        let memory_bytes =
            projection_memory(shape, &rows, &columns, annotations.as_ref(), anndata)?;
        let cells = u128::from(shape.rows) * u128::from(shape.columns);
        let logical_bytes = (cells * u128::from(shape.kind.element_bytes())).try_into()?;
        let output_bytes = if anndata {
            // The encoder retains the staged file parts covered by projection memory.
            // Allow additional room for the file structure and index.
            u128::from(memory_bytes) + 1024 * 1024
        } else {
            // A decimal f64 can need over 320 bytes (including leading zeros).
            // An unsigned 32-bit count needs at most ten digits. Include one
            // delimiter per cell and allow quoting/doubling every label byte.
            let cell_width = if shape.kind == MatrixKind::Counts {
                11
            } else {
                330
            };
            let annotation_labels = annotations.iter().flat_map(|(a, b)| [a, b]);
            let labels: u128 = [&rows, &columns]
                .into_iter()
                .chain(annotation_labels)
                .map(|axis| u128::from(axis.strings.len) * 2 + u128::from(axis.strings.rows) * 3)
                .sum();
            cells * cell_width + labels + 64 * 1024
        };
        source.finish_read(fence)?;
        Ok(Self {
            shape,
            memory_bytes,
            output_bytes: output_bytes
                .try_into()
                .context("native matrix projection output size overflow")?,
            logical_bytes,
        })
    }
}

struct MatrixLayout {
    shape: MatrixShape,
    data: Dataset,
    layout: ChunkLayout,
    rows: Axis,
    columns: Axis,
    annotations: Option<(Axis, Axis)>,
}

impl MatrixLayout {
    fn read(file: &hdf5_pure::File, source: &HdfSource, fence: &Fence<'_>) -> Result<Self> {
        let bytes = source.len();
        let schema = scalar(file, "rnaa_matrix_schema", bytes)?;
        let kind = match scalar(file, "kind", bytes)? {
            1 => MatrixKind::Counts,
            2 => MatrixKind::Expression,
            3 => MatrixKind::DenseCorrelation,
            _ => bail!("unsupported native matrix kind"),
        };
        let annotated = match scalar(file, "annotations", bytes)? {
            0 => false,
            1 => true,
            _ => bail!("invalid native matrix annotations flag"),
        };
        let dimensions = dataset(file, "dimensions", integer(8), Some(2), bytes)?
            .data
            .read_rows::<u64>(0..2)?;
        let (r, c) = (dimensions[0], dimensions[1]);
        let cells = r
            .checked_mul(c)
            .context("native matrix dimensions overflow")?;
        let data = file.dataset("values")?;
        let filtered = match (schema, data.filters()?.as_slice()) {
            (1, []) => false,
            (2, [FilterId::Deflate]) => true,
            _ => bail!("unsupported native matrix schema or numerical filter"),
        };
        if kind == MatrixKind::DenseCorrelation && r != c {
            bail!("native dense correlation matrix must be square");
        }
        let datatype = if kind == MatrixKind::Counts {
            integer(4)
        } else {
            float()
        };
        let layout =
            ChunkLayout::check(&data, Some(cells), CELL_WINDOW, datatype, filtered, bytes)?;
        let rows = Axis::open(file, "rows", r, source, fence)?;
        let columns = Axis::open(file, "columns", c, source, fence)?;
        let annotations = annotated
            .then(|| {
                Ok::<_, anyhow::Error>((
                    Axis::open(file, "symbols", r, source, fence)?,
                    Axis::open(file, "biotypes", r, source, fence)?,
                ))
            })
            .transpose()?;
        let shape = MatrixShape {
            rows: r,
            columns: c,
            kind,
            annotated,
            row_id_bytes: rows.strings.len,
            column_id_bytes: columns.strings.len,
            max_row_id_bytes: rows.max,
            max_column_id_bytes: columns.max,
        };
        Ok(Self {
            shape,
            data,
            layout,
            rows,
            columns,
            annotations,
        })
    }
}

/// Authenticate an input before construction. Metadata is decoded
/// once; subsequent cell windows use the verified chunk locations directly.
pub struct MatrixReader {
    source: HdfSource,
    shape: MatrixShape,
    chunks: Vec<ChunkSpan>,
    decoded: Mutex<Option<(usize, Vec<u8>)>>,
    rows: Axis,
    columns: Axis,
    annotations: Option<(Axis, Axis)>,
}

impl MatrixReader {
    /// Working memory for native metadata, the chunk index and decode buffers.
    pub fn inspection_memory(file_bytes: u64) -> u64 {
        hdf_source::chunked_inspection_memory(file_bytes)
    }

    /// Production callers supply the verified observation. Fixtures may omit it.
    pub fn open(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        let (file, source) = hdf_source::open(file, observed, ReadMode::Chunked, fence)?;
        let MatrixLayout {
            shape,
            data,
            layout,
            rows,
            columns,
            annotations,
        } = MatrixLayout::read(&file, &source, fence)?;
        let chunks = layout.index(&data, source.len(), fence)?;
        if shape.kind == MatrixKind::DenseCorrelation
            && !rows
                .strings
                .same_contents(&columns.strings, &source, fence)?
        {
            return Err(Condition::InvalidInput
                .with_message("dense correlation matrix axes must have identical gene order"));
        }
        source.finish_read(fence)?;
        Ok(Self {
            source,
            shape,
            chunks,
            decoded: Mutex::new(None),
            rows,
            columns,
            annotations,
        })
    }
    pub fn shape(&self) -> MatrixShape {
        self.shape
    }

    /// Recheck the descriptor after consuming the last matrix data or metadata.
    pub fn verify_input(&self) -> Result<()> {
        self.source.verify()
    }
    /// Largest decoded biotype field, measured from bounded offset inspection.
    pub fn biotype_max_bytes(&self) -> Option<u64> {
        self.annotations.as_ref().map(|(_, biotypes)| biotypes.max)
    }
    pub fn biotype(&self, row: u64, fence: &Fence<'_>) -> Result<String> {
        let (_, biotypes) = self
            .annotations
            .as_ref()
            .context("matrix has no embedded gene annotations")?;
        biotypes.get(&self.source, row, fence)
    }
    pub fn annotation(&self, row: u64, fence: &Fence<'_>) -> Result<(String, String)> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        let (symbols, biotypes) = self
            .annotations
            .as_ref()
            .context("matrix has no embedded gene annotations")?;
        let symbol = symbols.get(&self.source, row, fence)?;
        let biotype = biotypes.get(&self.source, row, fence)?;
        Ok((symbol, biotype))
    }
    pub fn columns(&self, fence: &Fence<'_>) -> Result<Vec<String>> {
        let mut columns = Vec::new();
        self.columns.strings.visit(&self.source, fence, |_, id| {
            columns.push(id.to_owned());
            Ok(())
        })?;
        Ok(columns)
    }
    pub fn columns_match(&self, samples: &[String], fence: &Fence<'_>) -> Result<bool> {
        if self.shape.columns != samples.len() as u64
            || self.shape.column_id_bytes != samples.iter().map(|id| id.len() as u64).sum::<u64>()
        {
            return Ok(false);
        }
        let mut matches = true;
        self.columns
            .strings
            .visit(&self.source, fence, |column, id| {
                matches &= samples[column as usize] == id;
                Ok(())
            })?;
        Ok(matches)
    }
    pub fn row_id(&self, row: u64, fence: &Fence<'_>) -> Result<String> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        self.rows.get(&self.source, row, fence)
    }
    #[cfg(test)]
    pub(super) fn read_cell_window(
        &self,
        start: u64,
        count: u64,
        fence: &Fence<'_>,
    ) -> Result<Vec<f64>> {
        let mut output = Vec::new();
        self.append_cell_window(start, count, &mut output, fence)?;
        Ok(output)
    }
    fn append_cell_window(
        &self,
        start: u64,
        count: u64,
        output: &mut Vec<f64>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let end = start
            .checked_add(count)
            .context("native matrix read overflow")?;
        if count > READ_CELL_WINDOW || end > self.shape.rows * self.shape.columns {
            bail!("native matrix read exceeds its bounded cell window");
        }
        let width = self.shape.kind.element_bytes();
        output.reserve(count.try_into()?);
        fence.check()?;
        let mut cursor = start;
        while cursor < end {
            let chunk = usize::try_from(cursor / CELL_WINDOW)?;
            let within = cursor % CELL_WINDOW;
            let mut take = (CELL_WINDOW - within).min(end - cursor);
            let span = &self.chunks[chunk];
            if span.deflated {
                fence.poll()?;
                let mut cached = self
                    .decoded
                    .lock()
                    .map_err(|_| anyhow::anyhow!("native matrix chunk cache is unavailable"))?;
                if cached
                    .as_ref()
                    .is_none_or(|(previous, _)| *previous != chunk)
                {
                    *cached = Some((
                        chunk,
                        span.read(&self.source, (CELL_WINDOW * width) as usize)?,
                    ));
                }
                self.source.verify()?;
                let (_, data) = cached.as_ref().expect("decoded chunk is present");
                let start = (within * width) as usize;
                self.append_decoded_values(&data[start..start + (take * width) as usize], output)?;
            } else {
                let address = span.address + within * width;
                for next in &self.chunks[chunk + 1..] {
                    if cursor + take == end
                        || next.deflated
                        || next.address != address + take * width
                    {
                        break;
                    }
                    take += CELL_WINDOW.min(end - cursor - take);
                }
                if count >= CELL_WINDOW {
                    fence.poll()?;
                }
                let data = self
                    .source
                    .read_exact_at(address, usize::try_from(take * width)?)?;
                self.append_decoded_values(&data, output)?;
            }
            cursor += take;
        }
        Ok(())
    }

    fn append_decoded_values(&self, data: &[u8], output: &mut Vec<f64>) -> Result<()> {
        for element in data.chunks_exact(self.shape.kind.element_bytes() as usize) {
            let value = if self.shape.kind == MatrixKind::Counts {
                u32::from_le_bytes(element.try_into()?) as f64
            } else {
                f64::from_le_bytes(element.try_into()?)
            };
            if self.shape.kind != MatrixKind::DenseCorrelation && !value.is_finite() {
                bail!("expression matrix values must be finite");
            }
            output.push(value);
        }
        Ok(())
    }
    pub fn row_values(&self, row: u64, fence: &Fence<'_>) -> Result<Vec<f64>> {
        let mut output = Vec::new();
        self.append_row_values(row, &mut output, fence)?;
        Ok(output)
    }

    fn row_windows(&self, row: u64) -> impl Iterator<Item = (u64, u64)> {
        let columns = self.shape.columns;
        let start = row * columns;
        (0..columns)
            .step_by(READ_CELL_WINDOW as usize)
            .map(move |offset| (start + offset, READ_CELL_WINDOW.min(columns - offset)))
    }

    /// Decode one row into the tail of `output`. On error its length is restored.
    pub fn append_row_values(
        &self,
        row: u64,
        output: &mut Vec<f64>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        let initial_len = output.len();
        let result = self
            .row_windows(row)
            .try_for_each(|(start, count)| self.append_cell_window(start, count, output, fence));
        if result.is_err() {
            output.truncate(initial_len);
        }
        result
    }
    pub fn export(&self, mut writer: Tables<impl Write>, fence: &Fence<'_>) -> Result<()> {
        let annotated = writer.annotated();
        if annotated && self.annotations.is_none() {
            bail!("matrix has no annotations");
        }
        writer.field("gene_id")?;
        writer.annotations("gene_symbol", "gene_biotype")?;
        self.columns
            .strings
            .visit(&self.source, fence, |_, id| writer.field(id))?;
        writer.end_row()?;
        let mut values = Vec::new();
        self.rows.strings.visit(&self.source, fence, |row, id| {
            writer.field(id)?;
            if annotated {
                let (symbol, biotype) = self.annotation(row, fence)?;
                writer.annotations(&symbol, &biotype)?;
            }
            for (start, count) in self.row_windows(row) {
                values.clear();
                self.append_cell_window(start, count, &mut values, fence)?;
                for &number in &values {
                    writer.number(Some(number))?;
                }
            }
            writer.end_row()
        })?;
        writer.flush()?;
        self.source.finish_read(fence)
    }
}

fn projection_memory(
    shape: MatrixShape,
    rows: &Axis,
    columns: &Axis,
    annotations: Option<&(Axis, Axis)>,
    anndata: bool,
) -> Result<u64> {
    let axes = [rows, columns]
        .into_iter()
        .chain(annotations.into_iter().flat_map(|(a, b)| [a, b]));
    let labels = if anndata {
        // Strings, string references and variable-length encoded descriptors
        // can coexist with the builder's metadata.
        axes.map(|labels| {
            u128::from(labels.strings.rows) * 192 + u128::from(labels.strings.len) * 8
        })
        .sum::<u128>()
    } else {
        // Offset and byte windows coexist with any long label and row annotations.
        2 * crate::hdf_output::BYTE_WINDOW as u128
            + axes.map(|labels| u128::from(labels.max) * 2).sum::<u128>()
    };
    let cells = if anndata {
        // Transposed values, compressed chunks with possible padding,
        // and the chunk index.
        u128::from(shape.rows)
            * u128::from(shape.columns)
            * u128::from(shape.kind.element_bytes())
            * 4
            + u128::from(shape.columns) * 16
    } else {
        0
    };
    (labels + cells)
        .try_into()
        .context("native matrix projection memory estimate overflow")
}

struct Axis {
    strings: StringArray,
    max: u64,
}

impl Axis {
    fn open(
        file: &hdf5_pure::File,
        name: &str,
        rows: u64,
        source: &HdfSource,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let strings = StringArray::open(file, name, rows, source)?;
        let max = strings.max_width(source, fence)?;
        Ok(Self { strings, max })
    }

    fn get(&self, source: &HdfSource, row: u64, fence: &Fence<'_>) -> Result<String> {
        fence.check()?;
        self.strings.get(source, row, fence)
    }
}
