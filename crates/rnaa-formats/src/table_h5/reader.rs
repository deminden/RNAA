use super::{READ_BYTES, TableKind, WINDOW};
use crate::{
    hdf_source as source,
    quant_h5::{float, integer},
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, Datatype, Layout};
use std::{fs::File, io::Write};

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

/// Callers must authenticate the actual consumed stream into a privately frozen
/// file BEFORE opening HDF5, and admit that copy's complete disk lifetime.
pub struct TableReader {
    shape: TableShape,
    ids: Strings,
    annotations: Option<(Strings, Strings)>,
    columns: Vec<(Dataset, Dataset)>,
}
impl TableReader {
    pub fn from_frozen_file(file: File) -> Result<Self> {
        let bytes = file.metadata()?.len();
        let file = source::open(file)?;
        if scalar(&file, "rnaa_table_schema", bytes)? != 1 {
            bail!("unsupported native HDF5 table schema");
        }
        let kind = match scalar(&file, "kind", bytes)? {
            1 => TableKind::DeResults,
            2 => TableKind::SizeFactors,
            _ => bail!("unsupported native HDF5 table kind"),
        };
        let annotated = match scalar(&file, "annotations", bytes)? {
            0 => false,
            1 if kind == TableKind::DeResults => true,
            _ => bail!("invalid native HDF5 table annotations flag"),
        };
        let first = dataset(&file, kind.columns()[0], float(), None, bytes)?;
        let rows = first.shape()?[0];
        if rows == 0 {
            bail!("native HDF5 table contains no rows");
        }
        let ids = Strings::open(&file, "ids", rows, bytes)?;
        let annotations = annotated
            .then(|| {
                Ok::<_, anyhow::Error>((
                    Strings::open(&file, "symbols", rows, bytes)?,
                    Strings::open(&file, "biotypes", rows, bytes)?,
                ))
            })
            .transpose()?;
        let columns = kind
            .columns()
            .iter()
            .map(|name| {
                Ok((
                    dataset(&file, name, float(), Some(rows), bytes)?,
                    dataset(
                        &file,
                        &format!("{name}_valid"),
                        integer(1),
                        Some(rows),
                        bytes,
                    )?,
                ))
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            shape: TableShape {
                kind,
                rows,
                annotated,
            },
            ids,
            annotations,
            columns,
        })
    }
    pub fn shape(&self) -> TableShape {
        self.shape
    }

    /// Project plain or annotated TSV/CSV on demand. Read numerical columns in
    /// fixed row windows and long UTF-8 strings in bounded byte windows.
    pub fn export(
        &self,
        output: impl Write,
        delimiter: u8,
        annotated: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        if annotated && self.annotations.is_none() {
            bail!("native table has no annotations");
        }
        let mut writer = csv::WriterBuilder::new()
            .delimiter(delimiter)
            .from_writer(output);
        let mut header = vec![self.shape.kind.row_header()];
        if annotated {
            header.extend(["gene_symbol", "gene_biotype"]);
        }
        header.extend(self.shape.kind.columns());
        writer.write_record(header)?;
        self.visit_projection(annotated, check, |row| {
            let mut record = vec![row.id];
            if annotated {
                let (symbol, biotype) = row.annotations.context("missing table annotations")?;
                record.extend([symbol, biotype]);
            }
            record.extend(
                row.values
                    .into_iter()
                    .map(|value| value.map_or_else(String::new, |value| value.to_string())),
            );
            writer.write_record(record)?;
            Ok(())
        })?;
        writer.flush()?;
        check()
    }

    /// Decode bounded row windows. A missing value is distinct from zero/NaN;
    /// every validity mask and required-value policy is checked before delivery.
    pub fn visit(
        &self,
        check: &impl Fn() -> Result<()>,
        visitor: impl FnMut(TableRow) -> Result<()>,
    ) -> Result<()> {
        self.visit_projection(self.shape.annotated, check, visitor)
    }

    fn visit_projection(
        &self,
        annotated: bool,
        check: &impl Fn() -> Result<()>,
        mut visitor: impl FnMut(TableRow) -> Result<()>,
    ) -> Result<()> {
        for start in (0..self.shape.rows).step_by(WINDOW as usize) {
            check()?;
            let count = WINDOW.min(self.shape.rows - start);
            let columns = self
                .columns
                .iter()
                .map(|(data, valid)| {
                    Ok((
                        data.read_f64_rows(start, count)?,
                        valid.read_u8_rows(start, count)?,
                    ))
                })
                .collect::<Result<Vec<_>>>()?;
            for row in 0..count as usize {
                check()?;
                let id = self.ids.get(start + row as u64, check)?;
                if id.trim().is_empty() {
                    bail!("native HDF5 table contains an empty row ID");
                }
                let annotations = self
                    .annotations
                    .as_ref()
                    .filter(|_| annotated)
                    .map(|(symbols, biotypes)| {
                        Ok::<_, anyhow::Error>((
                            symbols.get(start + row as u64, check)?,
                            biotypes.get(start + row as u64, check)?,
                        ))
                    })
                    .transpose()?;
                let mut values = Vec::with_capacity(columns.len());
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
                visitor(TableRow {
                    id,
                    annotations,
                    values,
                })?;
            }
        }
        check()
    }
}

struct Strings {
    offsets: Dataset,
    bytes: Dataset,
    len: u64,
}
impl Strings {
    fn open(file: &hdf5_pure::File, name: &str, rows: u64, file_bytes: u64) -> Result<Self> {
        let offsets = dataset(
            file,
            &format!("{name}_offsets"),
            integer(8),
            Some(rows.checked_add(1).context("table shape overflow")?),
            file_bytes,
        )?;
        let bytes = dataset(file, &format!("{name}_bytes"), integer(1), None, file_bytes)?;
        let len = bytes.shape()?[0];
        if offsets.read_u64_rows(0, 1)? != [0] || offsets.read_u64_rows(rows, 1)? != [len] {
            bail!("invalid native HDF5 table string endpoints");
        }
        Ok(Self {
            offsets,
            bytes,
            len,
        })
    }
    fn get(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<String> {
        let offsets = self.offsets.read_u64_rows(row, 2)?;
        let (start, end) = (offsets[0], offsets[1]);
        if start > end || end > self.len {
            bail!("invalid native HDF5 table string offsets");
        }
        let mut bytes = Vec::new();
        for offset in (start..end).step_by(READ_BYTES as usize) {
            check()?;
            bytes.extend(
                self.bytes
                    .read_u8_rows(offset, READ_BYTES.min(end - offset))?,
            );
        }
        String::from_utf8(bytes).context("native HDF5 table string is not UTF-8")
    }
}

fn scalar(file: &hdf5_pure::File, name: &str, bytes: u64) -> Result<u32> {
    Ok(dataset(file, name, integer(4), Some(1), bytes)?.read_u32_rows(0, 1)?[0])
}
fn dataset(
    file: &hdf5_pure::File,
    name: &str,
    datatype: Datatype,
    count: Option<u64>,
    file_bytes: u64,
) -> Result<Dataset> {
    let data = file
        .dataset(name)
        .with_context(|| format!("missing native table dataset {name}"))?;
    let shape = data.shape()?;
    if data.datatype()? != datatype
        || shape.len() != 1
        || count.is_some_and(|n| n != shape[0])
        || !data.filters()?.is_empty()
    {
        bail!("unsupported native table type, shape or filters: {name}");
    }
    let expected = shape[0]
        .checked_mul(datatype.type_size() as u64)
        .context("table shape overflow")?;
    match data.layout()? {
        Layout::Contiguous {
            address: Some(address),
            size,
        } if size == expected
            && address
                .checked_add(size)
                .is_some_and(|end| end <= file_bytes) => {}
        Layout::Contiguous {
            address: None,
            size: 0,
        } if expected == 0 => {}
        _ => bail!(
            "native table dataset must be allocated contiguous storage within the file: {name}"
        ),
    }
    Ok(data)
}
