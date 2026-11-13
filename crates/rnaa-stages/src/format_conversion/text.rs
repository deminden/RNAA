use super::*;
use csv::StringRecord;
use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufRead, BufReader, Read},
};

#[derive(Debug, Clone, Copy)]
pub(super) struct Extent {
    pub records: u64,
    pub max_record_bytes: u64,
    pub max_fields: u64,
}

/// Measure decoded record bounds with fixed buffers, including quoted newlines,
/// escaped quotes, BOM, CRLF and a final unterminated record. No text is retained.
pub(super) fn extent(file: File, delimiter: u8, check: &impl Fn() -> Result<()>) -> Result<Extent> {
    let mut reader = BufReader::with_capacity(64 * 1024, file);
    let mut parser = csv_core::ReaderBuilder::new().delimiter(delimiter).build();
    let mut output = [0_u8; 64 * 1024];
    let mut extent = Extent {
        records: 0,
        max_record_bytes: 0,
        max_fields: 0,
    };
    let (mut bytes, mut fields) = (0_u64, 0_u64);
    loop {
        check()?;
        let input = reader.fill_buf()?;
        let (result, consumed, produced) = parser.read_field(input, &mut output);
        reader.consume(consumed);
        bytes = bytes
            .checked_add(produced as u64)
            .context("text record size overflow")?;
        match result {
            csv_core::ReadFieldResult::End => break,
            csv_core::ReadFieldResult::Field { record_end } => {
                fields = fields.checked_add(1).context("text field count overflow")?;
                if record_end {
                    extent.records = extent
                        .records
                        .checked_add(1)
                        .context("text row count overflow")?;
                    extent.max_record_bytes = extent.max_record_bytes.max(bytes);
                    extent.max_fields = extent.max_fields.max(fields);
                    (bytes, fields) = (0, 0);
                }
            }
            csv_core::ReadFieldResult::InputEmpty | csv_core::ReadFieldResult::OutputFull => {}
        }
    }
    check()?;
    Ok(extent)
}

pub(super) struct Header {
    pub columns: Vec<String>,
    pub annotated: bool,
    values: Vec<usize>,
    fields: usize,
}
impl Header {
    fn parse(
        record: &StringRecord,
        kind: ConversionKind,
        layout: TextLayout,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let (columns, values, annotated) = if kind == ConversionKind::Quant {
            let expected = ["target_id", "length", "eff_length", "est_counts", "tpm"];
            if record.len() != expected.len()
                || expected
                    .iter()
                    .any(|name| !record.iter().any(|s| s == *name))
            {
                bail!(
                    "canonical quant conversion requires witnessed target_id, length, eff_length, est_counts and tpm; physical length is never synthesized"
                );
            }
            // Quant row IDs may appear in any source column. Normalize only the
            // representation; the original byte witness still identifies it.
            let values = expected
                .iter()
                .map(|name| record.iter().position(|s| s == *name).unwrap())
                .collect::<Vec<_>>();
            (
                expected[1..].iter().map(|s| (*s).into()).collect(),
                values,
                false,
            )
        } else {
            let expected = if kind == ConversionKind::SizeFactors {
                "sample"
            } else {
                "gene_id"
            };
            if record.get(0) != Some(expected) {
                bail!("retained table has an unsupported identifier header");
            }
            let annotated = layout == TextLayout::GeneAnnotations;
            if annotated
                && (kind == ConversionKind::SizeFactors
                    || record.get(1) != Some("gene_symbol")
                    || record.get(2) != Some("gene_biotype"))
            {
                bail!(
                    "retained table annotations must have both original symbol and biotype columns"
                );
            }
            let start = if annotated { 3 } else { 1 };
            let columns = record
                .iter()
                .skip(start)
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let mut unique = BTreeSet::new();
            for column in &columns {
                check()?;
                if !unique.insert(column) {
                    bail!("retained table contains duplicate numerical column names");
                }
            }
            drop(unique);
            if columns.is_empty() || columns.iter().any(|s| s.trim().is_empty()) {
                bail!("retained table has empty numerical columns");
            }
            if let Some(table) = kind.table()
                && !columns
                    .iter()
                    .map(String::as_str)
                    .eq(table.columns().iter().copied())
            {
                bail!("retained numerical table columns differ from the registered role");
            }
            (columns, (start..record.len()).collect(), annotated)
        };
        Ok(Self {
            columns,
            values,
            annotated,
            fields: record.len(),
        })
    }
    fn row(
        &self,
        record: &StringRecord,
        kind: ConversionKind,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Row> {
        if record.len() != self.fields {
            bail!("retained text row has a different width from its header");
        }
        let id = record[if kind == ConversionKind::Quant {
            self.values[0]
        } else {
            0
        }]
        .to_owned();
        if id.trim().is_empty() {
            bail!("retained text has an empty row ID");
        }
        let annotations = self
            .annotated
            .then(|| (record[1].to_owned(), record[2].to_owned()));
        let indices = if kind == ConversionKind::Quant {
            &self.values[1..]
        } else {
            &self.values[..]
        };
        let values = indices
            .iter()
            .enumerate()
            .map(|(column, index)| {
                if column.is_multiple_of(1024) {
                    check()?;
                }
                let value = &record[*index];
                if kind == ConversionKind::DeResults && column > 0 && matches!(value, "" | "NA") {
                    return Ok(None);
                }
                let number = value
                    .parse::<f64>()
                    .context("invalid retained numerical value")?;
                match kind {
                    ConversionKind::Counts => {
                        exact_u32(number, false)?;
                    }
                    ConversionKind::Expression if !number.is_finite() => {
                        bail!("retained expression values must be finite")
                    }
                    ConversionKind::SizeFactors if !number.is_finite() || number <= 0.0 => {
                        bail!("retained size factors must be positive and finite")
                    }
                    _ => {}
                }
                Ok(Some(number))
            })
            .collect::<Result<Vec<_>>>()?;
        if kind == ConversionKind::Quant {
            exact_u32(values[0].unwrap(), true)?;
            if id.len() > rnaa_formats::quant_h5::MAX_ID_BYTES
                || id.bytes().any(|b| matches!(b, 0 | b'\t' | b'\r' | b'\n'))
            {
                bail!("retained quant ID is outside the canonical identifier contract");
            }
            let (effective, counts, tpm) =
                (values[1].unwrap(), values[2].unwrap(), values[3].unwrap());
            if [effective, counts, tpm]
                .iter()
                .any(|n| !n.is_finite() || *n < 0.0)
                || (effective == 0.0 && (counts != 0.0 || tpm != 0.0))
            {
                bail!("retained quant values are outside the canonical abundance contract");
            }
        }
        Ok(Row {
            id,
            annotations,
            values,
        })
    }
}

pub(super) fn exact_u32(number: f64, positive: bool) -> Result<u32> {
    if !number.is_finite()
        || number < 0.0
        || number > u32::MAX as f64
        || number.fract() != 0.0
        || number.to_bits() == (-0.0_f64).to_bits()
        || (positive && number == 0.0)
    {
        bail!("retained value cannot be represented as an exact canonical u32");
    }
    Ok(number as u32)
}
pub(super) struct Row {
    pub id: String,
    pub annotations: Option<(String, String)>,
    pub values: Vec<Option<f64>>,
}

pub(super) fn visit(
    file: File,
    inspection: &TextInspection,
    check: &impl Fn() -> Result<()>,
    mut visitor: impl FnMut(&Header, Row) -> Result<()>,
) -> Result<semantic::Summary> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(inspection.delimiter)
        .from_reader(CheckedRead { file, check });
    let header_record = reader.headers()?;
    bound(header_record, inspection)?;
    let header = Header::parse(header_record, inspection.kind, inspection.layout, check)?;
    let mut fingerprint =
        semantic::Fingerprint::new(inspection.kind, &header.columns, header.annotated, check)?;
    let mut record = StringRecord::new();
    while reader.read_record(&mut record)? {
        check()?;
        bound(&record, inspection)?;
        let row = header.row(&record, inspection.kind, check)?;
        fingerprint.row(&row, check)?;
        visitor(&header, row)?;
    }
    let result = fingerprint.finish()?;
    if result.rows.checked_add(1) != Some(inspection.extent.records) {
        bail!("retained text row count differs from its bounded inspection");
    }
    if inspection.kind == ConversionKind::DenseCorrelation && result.rows != result.columns {
        bail!("retained dense correlation must be square");
    }
    check()?;
    Ok(result)
}

fn bound(record: &StringRecord, inspection: &TextInspection) -> Result<()> {
    if record.len() as u64 > inspection.extent.max_fields
        || record.as_slice().len() as u64 > inspection.extent.max_record_bytes
    {
        bail!("retained text record exceeds its inspected decoding bound");
    }
    Ok(())
}

struct CheckedRead<'a, C> {
    file: File,
    check: &'a C,
}
impl<C: Fn() -> Result<()>> Read for CheckedRead<'_, C> {
    fn read(&mut self, bytes: &mut [u8]) -> std::io::Result<usize> {
        (self.check)().map_err(std::io::Error::other)?;
        let count = bytes.len().min(64 * 1024);
        self.file.read(&mut bytes[..count])
    }
}
