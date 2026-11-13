use super::{CELL_WINDOW, MatrixKind, checkpoints::Checkpoints};
use crate::{
    hdf_source::{self, MatrixSource},
    quant_h5::{float, integer},
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{ChunkIndex, Dataset, Datatype, Layout, Source};
use std::{fs::File, io::Write};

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

/// Authenticate a privately frozen file before construction. Metadata is decoded
/// once; subsequent cell windows use the verified chunk locations directly.
pub struct MatrixReader {
    source: MatrixSource,
    checkpoints: Checkpoints,
    shape: MatrixShape,
    chunks: Vec<u64>,
    rows: Strings,
    columns: Strings,
    annotations: Option<(Strings, Strings)>,
}
impl MatrixReader {
    pub fn from_frozen_file(file: File, check: &impl Fn() -> Result<()>) -> Result<Self> {
        let bytes = file.metadata()?.len();
        let (file, source) = hdf_source::open_matrix(file)?;
        Self::open(file, source, bytes, check)
    }
    /// Owned bytes are immutable for this reader's lifetime. The caller must
    /// authenticate the complete consumed stream and bound this memory copy.
    pub fn from_frozen_bytes(bytes: Vec<u8>, check: &impl Fn() -> Result<()>) -> Result<Self> {
        let length = bytes.len() as u64;
        let (file, source) = hdf_source::open_matrix_bytes(bytes)?;
        Self::open(file, source, length, check)
    }
    fn open(
        file: hdf5_pure::File,
        source: MatrixSource,
        bytes: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        if scalar(&file, "rnaa_matrix_schema", bytes)? != 1 {
            bail!("unsupported native HDF5 matrix schema");
        }
        let kind = match scalar(&file, "kind", bytes)? {
            1 => MatrixKind::Counts,
            2 => MatrixKind::Expression,
            3 => MatrixKind::DenseCorrelation,
            _ => bail!("unsupported native matrix kind"),
        };
        let annotated = match scalar(&file, "annotations", bytes)? {
            0 => false,
            1 => true,
            _ => bail!("invalid native matrix annotations flag"),
        };
        let dimensions =
            dataset(&file, "dimensions", integer(8), Some(2), bytes)?.read_u64_rows(0, 2)?;
        let (r, c) = (dimensions[0], dimensions[1]);
        let cells = r
            .checked_mul(c)
            .context("native matrix dimensions overflow")?;
        if r == 0
            || c == 0
            || (kind == MatrixKind::DenseCorrelation && r != c)
            || cells
                .checked_mul(kind.element_bytes())
                .is_none_or(|n| n > bytes)
        {
            bail!("native matrix logical extent exceeds its physical file");
        }
        let data = file.dataset("values")?;
        if data.datatype()?
            != if kind == MatrixKind::Counts {
                integer(4)
            } else {
                float()
            }
            || data.shape()? != [cells]
            || !data.filters()?.is_empty()
            || !matches!(data.layout()?,Layout::Chunked{chunk_shape,index:ChunkIndex::ExtensibleArray} if chunk_shape==[CELL_WINDOW])
        {
            bail!("unsupported native matrix numerical type, shape, chunks or filters");
        }
        let stored = data.chunks()?;
        if stored.len() as u64 != cells.div_ceil(CELL_WINDOW) {
            bail!("native matrix must allocate every numerical chunk");
        }
        let mut chunks = Vec::with_capacity(stored.len());
        let mut end = 0;
        for (i, chunk) in stored.into_iter().enumerate() {
            if i.is_multiple_of(256) {
                check()?;
            }
            let size = CELL_WINDOW * kind.element_bytes();
            if chunk.offset != [i as u64 * CELL_WINDOW]
                || chunk.storage_size != size
                || chunk.filter_mask().raw_bits() != 0
                || chunk.address < end
                || chunk.address.checked_add(size).is_none_or(|n| n > bytes)
            {
                bail!("invalid, missing, overlapping or out-of-file native matrix chunks");
            }
            end = chunk.address + size;
            chunks.push(chunk.address);
        }
        let rows = Strings::open(&file, "rows", r, bytes, &source, check)?;
        let columns = Strings::open(&file, "columns", c, bytes, &source, check)?;
        if kind == MatrixKind::DenseCorrelation {
            for index in 0..r {
                if !rows.same_at(&columns, &source, index, check)? {
                    bail!("dense correlation matrix axes must have identical gene order");
                }
            }
        }
        let annotations = annotated
            .then(|| {
                Ok::<_, anyhow::Error>((
                    Strings::open(&file, "symbols", r, bytes, &source, check)?,
                    Strings::open(&file, "biotypes", r, bytes, &source, check)?,
                ))
            })
            .transpose()?;
        let shape = MatrixShape {
            rows: r,
            columns: c,
            kind,
            annotated,
            row_id_bytes: rows.len,
            column_id_bytes: columns.len,
            max_row_id_bytes: rows.max,
            max_column_id_bytes: columns.max,
        };
        check()?;
        Ok(Self {
            source,
            checkpoints: Checkpoints::default(),
            shape,
            chunks,
            rows,
            columns,
            annotations,
        })
    }
    pub fn shape(&self) -> MatrixShape {
        self.shape
    }
    /// Largest decoded biotype field, measured from bounded offset inspection.
    pub fn biotype_max_bytes(&self) -> Option<u64> {
        self.annotations.as_ref().map(|(_, biotypes)| biotypes.max)
    }
    pub fn biotype(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<String> {
        let (_, biotypes) = self
            .annotations
            .as_ref()
            .context("matrix has no embedded gene annotations")?;
        let value = biotypes.get(&self.source, row, check)?;
        self.checkpoints.advance(value.len() as u64, check)?;
        Ok(value)
    }
    pub fn annotation(
        &self,
        row: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<(String, String)> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        let (symbols, biotypes) = self
            .annotations
            .as_ref()
            .context("matrix has no embedded gene annotations")?;
        let symbol = symbols.get(&self.source, row, check)?;
        let biotype = biotypes.get(&self.source, row, check)?;
        self.checkpoints
            .advance((symbol.len() + biotype.len()) as u64, check)?;
        Ok((symbol, biotype))
    }
    pub fn columns(&self, check: &impl Fn() -> Result<()>) -> Result<Vec<String>> {
        let columns = (0..self.shape.columns)
            .map(|index| {
                let value = self.columns.get(&self.source, index, check)?;
                self.checkpoints.advance(value.len() as u64, check)?;
                Ok(value)
            })
            .collect::<Result<_>>()?;
        check()?;
        Ok(columns)
    }
    pub fn row_id(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<String> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        let value = self.rows.get(&self.source, row, check)?;
        self.checkpoints.advance(value.len() as u64, check)?;
        Ok(value)
    }
    pub fn read_cells(
        &self,
        start: u64,
        count: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Vec<f64>> {
        if count > CELL_WINDOW
            || start
                .checked_add(count)
                .is_none_or(|n| n > self.shape.rows * self.shape.columns)
        {
            bail!("native matrix read exceeds its bounded cell window");
        }
        let width = self.shape.kind.element_bytes();
        let mut output = Vec::with_capacity(count.try_into()?);
        let mut cursor = start;
        while cursor < start + count {
            let chunk = cursor / CELL_WINDOW;
            let within = cursor % CELL_WINDOW;
            let take = (CELL_WINDOW - within).min(start + count - cursor);
            self.checkpoints.advance(take * width, check)?;
            let address = self.chunks[usize::try_from(chunk)?] + within * width;
            let data = self
                .source
                .read_exact_at(address, usize::try_from(take * width)?)?;
            for element in data.chunks_exact(width as usize) {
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
            cursor += take;
        }
        Ok(output)
    }
    pub fn row_values(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<Vec<f64>> {
        if row >= self.shape.rows {
            bail!("matrix row is outside its dimensions");
        }
        let mut output = Vec::new();
        for offset in (0..self.shape.columns).step_by(CELL_WINDOW as usize) {
            output.extend(self.read_cells(
                row * self.shape.columns + offset,
                CELL_WINDOW.min(self.shape.columns - offset),
                check,
            )?);
        }
        Ok(output)
    }
    pub fn export(
        &self,
        output: impl Write,
        delimiter: u8,
        annotated: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        if annotated && self.annotations.is_none() {
            bail!("matrix has no annotations");
        }
        let mut writer = csv::WriterBuilder::new()
            .delimiter(delimiter)
            .from_writer(output);
        writer.write_field("gene_id")?;
        if annotated {
            writer.write_field("gene_symbol")?;
            writer.write_field("gene_biotype")?;
        }
        for id in self.columns(check)? {
            writer.write_field(id)?;
        }
        writer.write_record(std::iter::empty::<&str>())?;
        for row in 0..self.shape.rows {
            if row.is_multiple_of(256) {
                check()?;
            }
            writer.write_field(self.row_id(row, check)?)?;
            if annotated {
                let (symbols, biotypes) = self
                    .annotations
                    .as_ref()
                    .context("missing matrix annotations")?;
                let symbol = symbols.get(&self.source, row, check)?;
                let biotype = biotypes.get(&self.source, row, check)?;
                self.checkpoints
                    .advance((symbol.len() + biotype.len()) as u64, check)?;
                writer.write_field(symbol)?;
                writer.write_field(biotype)?;
            }
            for offset in (0..self.shape.columns).step_by(CELL_WINDOW as usize) {
                for number in self.read_cells(
                    row * self.shape.columns + offset,
                    CELL_WINDOW.min(self.shape.columns - offset),
                    check,
                )? {
                    writer.write_field(number.to_string())?;
                }
            }
            writer.write_record(std::iter::empty::<&str>())?;
        }
        writer.flush()?;
        check()
    }
}

struct Strings {
    offsets: u64,
    bytes: u64,
    len: u64,
    max: u64,
    rows: u64,
}
impl Strings {
    fn open(
        file: &hdf5_pure::File,
        name: &str,
        rows: u64,
        file_bytes: u64,
        source: &MatrixSource,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let offsets = dataset(
            file,
            &format!("{name}_offsets"),
            integer(8),
            Some(rows.checked_add(1).context("matrix axis shape overflow")?),
            file_bytes,
        )?;
        let bytes = dataset(file, &format!("{name}_bytes"), integer(1), None, file_bytes)?;
        let len = bytes.shape()?[0];
        let offsets = location(&offsets)?;
        let bytes = location(&bytes)?;
        let mut previous = 0;
        let mut max = 0;
        for start in (0..rows + 1).step_by(CELL_WINDOW as usize) {
            check()?;
            let count = CELL_WINDOW.min(rows + 1 - start);
            let data = source.read_exact_at(offsets + start * 8, (count * 8).try_into()?)?;
            for (i, raw) in data.as_chunks::<8>().0.iter().enumerate() {
                let next = u64::from_le_bytes(*raw);
                if (start == 0 && i == 0 && next != 0) || next < previous || next > len {
                    bail!("invalid native matrix UTF-8 offsets");
                }
                max = max.max(next - previous);
                previous = next;
            }
        }
        if previous != len {
            bail!("invalid native matrix UTF-8 endpoint");
        }
        Ok(Self {
            offsets,
            bytes,
            len,
            max,
            rows,
        })
    }
    fn range(&self, source: &MatrixSource, row: u64) -> Result<std::ops::Range<u64>> {
        if row >= self.rows {
            bail!("native matrix label index exceeds its axis");
        }
        let data = source.read_exact_at(self.offsets + row * 8, 16)?;
        let start = u64::from_le_bytes(data[..8].try_into()?);
        let end = u64::from_le_bytes(data[8..].try_into()?);
        if start > end || end > self.len {
            bail!("invalid native matrix string offsets");
        }
        Ok(start..end)
    }
    /// Inspection compares dense axes in fixed windows, before decoded label
    /// memory has been admitted. A single huge ID must not allocate here.
    fn same_at(
        &self,
        other: &Self,
        source: &MatrixSource,
        row: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<bool> {
        let left = self.range(source, row)?;
        let right = other.range(source, row)?;
        if left.end - left.start != right.end - right.start {
            return Ok(false);
        }
        if row.is_multiple_of(1024) {
            check()?;
        }
        for offset in (0..(left.end - left.start)).step_by(64 * 1024) {
            let len = (64 * 1024).min((left.end - left.start) - offset) as usize;
            if len == 64 * 1024 {
                check()?;
            }
            if source.read_exact_at(self.bytes + left.start + offset, len)?
                != source.read_exact_at(other.bytes + right.start + offset, len)?
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
    fn get(
        &self,
        source: &MatrixSource,
        row: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<String> {
        if row >= self.rows {
            bail!("native matrix label index exceeds its axis");
        }
        let data = source.read_exact_at(self.offsets + row * 8, 16)?;
        let start = u64::from_le_bytes(data[..8].try_into()?);
        let end = u64::from_le_bytes(data[8..].try_into()?);
        if start > end || end > self.len {
            bail!("invalid native matrix string offsets");
        }
        let mut output = Vec::new();
        for offset in (start..end).step_by(64 * 1024) {
            if end - start >= 64 * 1024 {
                check()?;
            }
            output.extend(source.read_exact_at(
                self.bytes + offset,
                (64 * 1024).min(end - offset).try_into()?,
            )?);
        }
        String::from_utf8(output).context("native matrix label is not UTF-8")
    }
}
fn scalar(file: &hdf5_pure::File, name: &str, bytes: u64) -> Result<u32> {
    Ok(dataset(file, name, integer(4), Some(1), bytes)?.read_u32_rows(0, 1)?[0])
}
fn location(data: &Dataset) -> Result<u64> {
    match data.layout()? {
        Layout::Contiguous {
            address: Some(address),
            ..
        } => Ok(address),
        Layout::Contiguous {
            address: None,
            size: 0,
        } => Ok(0),
        _ => bail!("native matrix labels must be contiguous"),
    }
}
fn dataset(
    file: &hdf5_pure::File,
    name: &str,
    datatype: Datatype,
    count: Option<u64>,
    bytes: u64,
) -> Result<Dataset> {
    let data = file
        .dataset(name)
        .with_context(|| format!("missing native matrix dataset {name}"))?;
    let shape = data.shape()?;
    if data.datatype()? != datatype
        || shape.len() != 1
        || count.is_some_and(|n| shape[0] != n)
        || !data.filters()?.is_empty()
    {
        bail!("invalid native matrix dataset type, shape or filters: {name}");
    }
    let expected = shape[0]
        .checked_mul(datatype.type_size() as u64)
        .context("matrix extent overflow")?;
    match data.layout()? {
        Layout::Contiguous {
            address: Some(address),
            size,
        } if size == expected && address.checked_add(size).is_some_and(|n| n <= bytes) => {}
        Layout::Contiguous {
            address: None,
            size: 0,
        } if expected == 0 => {}
        _ => bail!("native matrix metadata storage must be allocated within its file"),
    }
    Ok(data)
}
