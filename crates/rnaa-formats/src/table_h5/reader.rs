use super::{TableKind, WINDOW};
use crate::delimited::Tables;
use crate::hdf_source::{self as source, ReadMode, dataset, float, integer, scalar};
use crate::hdf_strings::StringArray;
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, Source};
use rnaa_runtime::Fence;
use std::{
    fs::{File, Metadata},
    io::Write,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TableShape {
    pub kind: TableKind,
    pub rows: u64,
    pub annotated: bool,
}

/// Raw typed values retain validity and IEEE bits without a text round trip.
#[derive(Debug)]
pub struct TableRow {
    pub id: String,
    pub annotations: Option<(String, String)>,
    pub values: Vec<Option<f64>>,
}

/// Callers authenticate the opened descriptor and admit HDF5 inspection before
/// constructing the reader. The source guards its identity during reads.
pub struct TableReader {
    source: source::HdfSource,
    shape: TableShape,
    ids: StringArray,
    annotations: Option<(StringArray, StringArray)>,
    columns: Vec<(Dataset, Dataset)>,
    /// Names of the columns.
    names: Vec<&'static str>,
    estimability: Option<String>,
}
impl TableReader {
    /// Production callers supply the verified observation. Fixtures may omit it.
    pub fn open(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        Self::open_with_mode(file, observed, ReadMode::Contiguous, fence)
    }

    /// Bound one exported row from the authenticated string offset arrays.
    pub fn export_memory_bytes(file: File, observed: &Metadata, fence: &Fence<'_>) -> Result<u64> {
        let reader = Self::open_with_mode(file, Some(observed), ReadMode::Projection, fence)?;
        let labels =
            std::iter::once(&reader.ids).chain(reader.annotations.iter().flat_map(|(a, b)| [a, b]));
        // Hold one row's owned strings, including vector growth, alongside
        // fixed numeric windows, raw reads, and the metadata cache.
        let mut bytes = super::EXPORT_WORK_MEMORY;
        for label in labels {
            bytes = label
                .max_width(&reader.source, fence)?
                .checked_mul(2)
                .and_then(|width| bytes.checked_add(width))
                .context("native table export row memory overflow")?;
        }
        reader.source.verify()?;
        Ok(bytes)
    }

    fn open_with_mode(
        file: File,
        observed: Option<&Metadata>,
        mode: ReadMode,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let (file, source) = source::open(file, observed, mode, fence)?;
        let bytes = source.len();
        if scalar(&file, "rnaa_table_schema", bytes)? != 1 {
            bail!("unsupported native HDF5 table schema");
        }
        let kind = match scalar(&file, "kind", bytes)? {
            1 => TableKind::DeResults,
            2 => TableKind::SizeFactors,
            3 => TableKind::TranscriptResults,
            _ => bail!("unsupported native HDF5 table kind"),
        };
        let annotated = match scalar(&file, "annotations", bytes)? {
            0 => false,
            1 if kind != TableKind::SizeFactors => true,
            _ => bail!("invalid native HDF5 table annotations flag"),
        };
        let mut names = kind.columns().to_vec();
        if kind == TableKind::TranscriptResults && file.dataset(super::STAGEWISE[0]).is_ok() {
            names.extend(super::STAGEWISE);
        }
        let first = dataset(&file, names[0], float(), None, bytes)?;
        let rows = first.len;
        if rows == 0 {
            bail!("native HDF5 table contains no rows");
        }
        let labels = |name| {
            let labels = StringArray::open(&file, name, rows, &source)?;
            // Projection checks every offset while measuring maximum width.
            if !matches!(mode, ReadMode::Projection) {
                labels.validate_endpoints(&source)?;
            }
            Ok::<_, anyhow::Error>(labels)
        };
        let ids = labels("ids")?;
        let annotations = annotated
            .then(|| Ok::<_, anyhow::Error>((labels("symbols")?, labels("biotypes")?)))
            .transpose()?;
        let mask = |name| {
            dataset(
                &file,
                &format!("{name}_valid"),
                integer(1),
                Some(rows),
                bytes,
            )
            .map(|mask| mask.data)
        };
        let mut columns = vec![(first.data, mask(names[0])?)];
        for &name in &names[1..] {
            let data = dataset(&file, name, float(), Some(rows), bytes)?.data;
            columns.push((data, mask(name)?));
        }
        // Tables of RNAA before 0.13 lack it.
        let estimability = file
            .dataset(super::ESTIMABILITY)
            .is_ok()
            .then(|| {
                let text = dataset(&file, super::ESTIMABILITY, integer(1), None, bytes)?;
                if text.len > 64 {
                    bail!("invalid estimability in a native HDF5 table");
                }
                Ok(String::from_utf8(text.data.read_rows::<u8>(0..text.len)?)?)
            })
            .transpose()?;
        source.finish_read(fence)?;
        Ok(Self {
            estimability,
            source,
            shape: TableShape {
                kind,
                rows,
                annotated,
            },
            ids,
            annotations,
            columns,
            names,
        })
    }
    pub fn shape(&self) -> TableShape {
        self.shape
    }
    pub fn estimability(&self) -> Option<&str> {
        self.estimability.as_deref()
    }
    /// Values per exported row, without the identifier and the annotations.
    pub fn exported_columns(&self) -> usize {
        self.names.len() + usize::from(self.estimability.is_some())
    }

    /// Project plain or annotated TSV/CSV on demand. Read numerical columns in
    /// fixed row windows and long UTF-8 strings in bounded byte windows.
    pub fn export(&self, mut writer: Tables<impl Write>, fence: &Fence<'_>) -> Result<()> {
        let annotated = writer.annotated();
        if annotated && self.annotations.is_none() {
            bail!("native table has no annotations");
        }
        fence.poll()?;
        writer.field(self.shape.kind.row_header())?;
        let [first, second] = self.shape.kind.annotation_headers();
        writer.annotations(first, second)?;
        for column in &self.names {
            writer.field(column)?;
        }
        if self.estimability.is_some() {
            writer.field(super::ESTIMABILITY)?;
        }
        writer.end_row()?;
        self.visit_projection(annotated, fence, |id, annotations, values| {
            writer.field(id)?;
            if let Some((symbol, biotype)) = annotations {
                writer.annotations(&symbol, &biotype)?;
            }
            for &value in values {
                writer.number(value)?;
            }
            if let Some(estimability) = &self.estimability {
                writer.field(estimability)?;
            }
            writer.end_row()
        })?;
        writer.flush()?;
        self.source.finish_read(fence)
    }

    /// Decode bounded row windows. A missing value is distinct from zero/NaN;
    /// every validity mask and required-value policy is checked before delivery.
    pub fn visit(
        &self,
        fence: &Fence<'_>,
        mut visitor: impl FnMut(TableRow) -> Result<()>,
    ) -> Result<()> {
        self.visit_projection(self.shape.annotated, fence, |id, annotations, values| {
            visitor(TableRow {
                id: id.into(),
                annotations,
                values: values.to_vec(),
            })
        })
    }

    fn visit_projection(
        &self,
        annotated: bool,
        fence: &Fence<'_>,
        mut visitor: impl FnMut(&str, Option<(String, String)>, &[Option<f64>]) -> Result<()>,
    ) -> Result<()> {
        let mut values = Vec::with_capacity(self.columns.len());
        for start in (0..self.shape.rows).step_by(WINDOW as usize) {
            let count = WINDOW.min(self.shape.rows - start);
            let columns = self
                .columns
                .iter()
                .map(|(data, valid)| {
                    fence.poll()?;
                    Ok((
                        self.source
                            .decode(data.read_rows::<f64>(start..start + count))?,
                        self.source
                            .decode(valid.read_rows::<u8>(start..start + count))?,
                    ))
                })
                .collect::<Result<Vec<_>>>()?;
            self.ids
                .visit_batch(&self.source, start, count, None, fence, |row, id| {
                    if id.trim().is_empty() {
                        bail!("native HDF5 table contains an empty row ID");
                    }
                    let annotations = self
                        .annotations
                        .as_ref()
                        .filter(|_| annotated)
                        .map(|(symbols, biotypes)| {
                            Ok::<_, anyhow::Error>((
                                symbols.get(&self.source, start + row as u64, fence)?,
                                biotypes.get(&self.source, start + row as u64, fence)?,
                            ))
                        })
                        .transpose()?;
                    values.clear();
                    for (column, (numbers, validity)) in columns.iter().enumerate() {
                        let value = numbers[row];
                        match validity[row] {
                            0 if !self.shape.kind.required(column) && value.to_bits() == 0 => {
                                values.push(None)
                            }
                            1 if self.shape.kind != TableKind::SizeFactors
                                || (value.is_finite() && value > 0.0) =>
                            {
                                values.push(Some(value))
                            }
                            _ => bail!("invalid native HDF5 table value or validity mask"),
                        }
                    }
                    visitor(id, annotations, &values)
                })?;
        }
        self.source.finish_read(fence)
    }
}
