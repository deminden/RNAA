//! RNAA quantification: exact numerical values, with no execution metadata. Schema 2
//! compresses the identifiers of schema 1, which took three quarters of a file.
//!
//! Contiguous, unfiltered values make decoded sizes explicit before any value
//! allocation. UTF-8 identifiers use offsets rather than a padded string matrix.
//! This is an RNAA contract, not the historical kallisto HDF5 schema (which omits TPM).
use crate::{
    hdf_output,
    hdf_source::{self as source, ReadMode, dataset, float, integer, scalar},
    hdf_strings::StringArray,
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, FileBuilder, Source};
use rnaa_runtime::Fence;
use std::{
    fs::{File, Metadata},
    io::{Read, Write},
    str::FromStr,
};

pub const FORMAT: &str = "rnaa-quant-hdf5-v1";
pub const MAX_ID_BYTES: usize = 64 * 1024;
const ROW_WINDOW: u64 = 1024;

pub struct QuantRow<'a, Length = f64> {
    pub target_id: &'a str,
    pub length: Length,
    pub eff_length: f64,
    pub est_counts: f64,
    pub tpm: f64,
}

/// Stream kallisto abundance rows, borrowing the ID from the reused record.
pub fn visit_tsv<R: Read, Length: FromStr>(
    input: R,
    fence: &Fence<'_>,
    mut visit: impl FnMut(QuantRow<'_, Length>) -> Result<()>,
) -> Result<R>
where
    Length::Err: std::error::Error + Send + Sync + 'static,
{
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(input);
    let header = reader.headers()?;
    let column = |name| header.iter().position(|field| field == name);
    let [
        Some(id),
        Some(length),
        Some(effective),
        Some(counts),
        Some(tpm),
    ] = ["target_id", "length", "eff_length", "est_counts", "tpm"].map(column)
    else {
        bail!("missing required kallisto abundance columns");
    };
    if header.len() != 5 {
        bail!("invalid, missing or duplicate kallisto abundance columns");
    }
    let mut record = csv::StringRecord::new();
    while reader.read_record(&mut record)? {
        fence.check()?;
        visit(QuantRow {
            target_id: &record[id],
            length: record[length].parse()?,
            eff_length: record[effective].parse()?,
            est_counts: record[counts].parse()?,
            tpm: record[tpm].parse()?,
        })?;
    }
    Ok(reader.into_inner())
}

/// Finite, non-negative abundance values; a zero effective length only with
/// zero mass. Physical length is checked separately where it is required.
/// The single definition used by the writer, gene import and pooling.
pub fn valid_abundance(effective: f64, count: f64, tpm: f64) -> bool {
    effective.is_finite()
        && effective >= 0.0
        && count.is_finite()
        && count >= 0.0
        && tpm.is_finite()
        && tpm >= 0.0
        && !(effective == 0.0 && (count > 0.0 || tpm > 0.0))
}

impl<Length> QuantRow<'_, Length> {
    /// See [`valid_abundance`].
    pub fn has_valid_abundance(&self) -> bool {
        valid_abundance(self.eff_length, self.est_counts, self.tpm)
    }
}

/// Borrow the engine's results. No rounding, reordering or TPM reconstruction.
pub struct QuantValues<'a> {
    pub ids: &'a [&'a str],
    pub lengths: &'a [u32],
    pub effective_lengths: &'a [f64],
    pub counts: &'a [f64],
    pub tpm: &'a [f64],
}

pub fn write(output: impl Write, values: QuantValues<'_>, fence: &Fence<'_>) -> Result<()> {
    let n = values.ids.len();
    if n == 0
        || [
            values.lengths.len(),
            values.effective_lengths.len(),
            values.counts.len(),
            values.tpm.len(),
        ]
        .iter()
        .any(|&len| len != n)
    {
        bail!("native quant arrays must have the same nonzero length");
    }
    let ids = values.ids.iter().copied().enumerate().map(|(i, id)| {
        validate_id(id)?;
        validate_values(
            values.lengths[i] as f64,
            values.effective_lengths[i],
            values.counts[i],
            values.tpm[i],
        )?;
        Ok(id)
    });
    let mut file = FileBuilder::new();
    file.create_dataset("rnaa_schema").with_data::<u32>(&[2]);
    let packing = hdf_output::Packing::Deflate;
    let label_bytes = hdf_output::add_strings(&mut file, "ids", packing, ids, fence)?;
    file.create_dataset("lengths")
        .with_data::<u32>(values.lengths);
    file.create_dataset("eff_lengths")
        .with_data::<f64>(values.effective_lengths);
    file.create_dataset("est_counts")
        .with_data::<f64>(values.counts);
    file.create_dataset("tpm").with_data::<f64>(values.tpm);
    let limit = (n as u64)
        .checked_mul(28)
        .and_then(|size| size.checked_add(label_bytes))
        .and_then(|size| size.checked_add(1024 * 1024))
        .context("native quant HDF5 output size overflow")?;
    hdf_output::finish(
        file,
        output,
        Some((limit, "native quant HDF5 exceeds its planned output size")),
        fence,
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QuantShape {
    pub transcripts: u64,
    pub identifier_bytes: u64,
}

/// Read an authenticated file through a pinned descriptor.
pub struct QuantReader {
    source: source::HdfSource,
    shape: QuantShape,
    ids: StringArray,
    lengths: Dataset,
    effective: Dataset,
    counts: Dataset,
    tpm: Dataset,
}

impl QuantReader {
    /// Metadata, numeric windows and transcript identifiers are all bounded.
    pub const EXPORT_MEMORY_BYTES: u64 = 16 * 1024 * 1024;

    /// Production callers supply the verified observation. Fixtures may omit it.
    pub fn open(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        let (file, source) = source::open(file, observed, ReadMode::Contiguous, fence)?;
        let bytes = source.len();
        let open_ids = match scalar(&file, "rnaa_schema", bytes)? {
            1 => StringArray::open,
            2 => StringArray::open_deflated,
            _ => bail!("unsupported RNAA native quant HDF5 schema"),
        };
        let lengths = dataset(&file, "lengths", integer(4), None, bytes)?;
        let n = lengths.len;
        if n == 0 {
            bail!("native quant HDF5 contains no transcripts");
        }
        let ids = open_ids(&file, "ids", n, &source)?;
        let identifier_bytes = ids.len;
        if identifier_bytes < n
            || identifier_bytes
                > n.checked_mul(MAX_ID_BYTES as u64)
                    .context("identifier size overflow")?
        {
            bail!("invalid native quant identifier byte count");
        }
        ids.validate_endpoints(&source)?;
        let reader = Self {
            source,
            shape: QuantShape {
                transcripts: n,
                identifier_bytes,
            },
            ids,
            lengths: lengths.data,
            effective: dataset(&file, "eff_lengths", float(), Some(n), bytes)?.data,
            counts: dataset(&file, "est_counts", float(), Some(n), bytes)?.data,
            tpm: dataset(&file, "tpm", float(), Some(n), bytes)?.data,
        };
        reader.source.finish_read(fence)?;
        Ok(reader)
    }

    pub fn shape(&self) -> QuantShape {
        self.shape
    }

    pub fn visit(
        &self,
        fence: &Fence<'_>,
        mut row: impl FnMut(QuantRow<'_>) -> Result<()>,
    ) -> Result<()> {
        for start in (0..self.shape.transcripts).step_by(ROW_WINDOW as usize) {
            fence.poll()?;
            let n = ROW_WINDOW.min(self.shape.transcripts - start);
            let lengths = self
                .source
                .decode(self.lengths.read_rows::<u32>(start..start + n))?;
            let effective = self
                .source
                .decode(self.effective.read_rows::<f64>(start..start + n))?;
            let counts = self
                .source
                .decode(self.counts.read_rows::<f64>(start..start + n))?;
            let tpm = self
                .source
                .decode(self.tpm.read_rows::<f64>(start..start + n))?;
            self.ids.visit_batch(
                &self.source,
                start,
                n,
                Some(MAX_ID_BYTES as u64),
                fence,
                |i, id| {
                    validate_id(id)?;
                    validate_values(lengths[i] as f64, effective[i], counts[i], tpm[i])?;
                    row(QuantRow {
                        target_id: id,
                        length: lengths[i] as f64,
                        eff_length: effective[i],
                        est_counts: counts[i],
                        tpm: tpm[i],
                    })
                },
            )?;
        }
        self.source.finish_read(fence)
    }

    /// Text is an explicit projection; f64 Display round-trips the stored values.
    pub fn export(&self, output: impl Write, delimiter: u8, fence: &Fence<'_>) -> Result<()> {
        let mut writer = crate::delimited::Tables::single(output, delimiter, false);
        for field in ["target_id", "length", "eff_length", "est_counts", "tpm"] {
            writer.field(field)?;
        }
        writer.end_row()?;
        self.visit(fence, |row| {
            writer.field(row.target_id)?;
            for value in [row.length, row.eff_length, row.est_counts, row.tpm] {
                writer.number(Some(value))?;
            }
            writer.end_row()
        })?;
        writer.flush()?;
        self.source.verify()
    }
}

fn validate_id(id: &str) -> Result<()> {
    if id.trim().is_empty() || id.len() > MAX_ID_BYTES || id.contains(['\0', '\t', '\r', '\n']) {
        bail!("native quant transcript ID is empty, oversized or contains a control delimiter");
    }
    Ok(())
}

fn validate_values(length: f64, effective: f64, count: f64, tpm: f64) -> Result<()> {
    if length <= 0.0 || !valid_abundance(effective, count, tpm) {
        bail!("invalid native quant abundance values");
    }
    Ok(())
}

#[cfg(test)]
mod tests;
