//! RNAA quantification schema 1: exact numerical values, with no execution metadata.
//!
//! Contiguous, unfiltered datasets make decoded sizes explicit before any value
//! allocation. UTF-8 identifiers use offsets rather than a padded string matrix.
//! This is an RNAA contract, not the historical kallisto HDF5 schema (which omits TPM).
use crate::hdf_source as source;
use anyhow::{Context, Result, bail};
use hdf5_pure::{
    Dataset, Datatype, DatatypeByteOrder, FileBuilder, FixedPointType, FloatingPointType, Layout,
};
use std::{fs::File, io::Write};

pub const FORMAT: &str = "rnaa-quant-hdf5-v1";
pub const MAX_ID_BYTES: usize = 64 * 1024;
const ROW_WINDOW: u64 = 1024;

#[derive(Debug, Clone, PartialEq, serde::Deserialize)]
pub struct QuantRow {
    pub target_id: String,
    // Legacy single-run imports did not require physical length. Native HDF5
    // always supplies it; technical-run pooling validates it as positive.
    #[serde(default)]
    pub length: f64,
    pub eff_length: f64,
    pub est_counts: f64,
    pub tpm: f64,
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

impl QuantRow {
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

pub fn write(
    output: impl Write,
    values: QuantValues<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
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
    let mut offsets = Vec::with_capacity(n.checked_add(1).context("quant row count overflow")?);
    let mut ids = Vec::new();
    offsets.push(0_u64);
    for (i, id) in values.ids.iter().enumerate() {
        check()?;
        validate_id(id)?;
        validate_values(
            values.lengths[i] as f64,
            values.effective_lengths[i],
            values.counts[i],
            values.tpm[i],
        )?;
        ids.extend_from_slice(id.as_bytes());
        offsets.push(ids.len().try_into()?);
    }
    let mut file = FileBuilder::new();
    file.create_dataset("rnaa_schema").with_u32_data(&[1]);
    file.create_dataset("ids_offsets").with_u64_data(&offsets);
    file.create_dataset("ids_bytes").with_u8_data(&ids);
    file.create_dataset("lengths").with_u32_data(values.lengths);
    file.create_dataset("eff_lengths")
        .with_f64_data(values.effective_lengths);
    file.create_dataset("est_counts")
        .with_f64_data(values.counts);
    file.create_dataset("tpm").with_f64_data(values.tpm);
    check()?;
    let limit = (n as u64)
        .checked_mul(36)
        .and_then(|size| size.checked_add(ids.len() as u64))
        .and_then(|size| size.checked_add(1024 * 1024 + 8))
        .context("native quant HDF5 output size overflow")?;
    file.finish_to(CheckedOutput {
        inner: output,
        remaining: limit,
        check,
    })?;
    check()
}

struct CheckedOutput<'a, W, C> {
    inner: W,
    remaining: u64,
    check: &'a C,
}
impl<W: Write, C: Fn() -> Result<()>> Write for CheckedOutput<'_, W, C> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        (self.check)().map_err(std::io::Error::other)?;
        if bytes.len() as u64 > self.remaining {
            return Err(std::io::Error::other(
                "native quant HDF5 exceeds its planned output size",
            ));
        }
        let n = self.inner.write(&bytes[..bytes.len().min(64 * 1024)])?;
        self.remaining -= n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QuantShape {
    pub transcripts: u64,
    pub identifier_bytes: u64,
}

/// Own an immutable, privately frozen file, not a mutable project path. The caller
/// must authenticate the consumed bytes while freezing and admit its disk lifetime.
pub struct QuantReader {
    shape: QuantShape,
    offsets: Dataset,
    ids: Dataset,
    lengths: Dataset,
    effective: Dataset,
    counts: Dataset,
    tpm: Dataset,
}

impl QuantReader {
    pub fn from_frozen_file(file: File) -> Result<Self> {
        let bytes = file.metadata()?.len();
        let file = source::open(file)?;
        let schema = dataset(&file, "rnaa_schema", integer(4), Some(1), bytes)?;
        if schema.read_u32_rows(0, 1)? != [1] {
            bail!("unsupported RNAA native quant HDF5 schema");
        }
        let lengths = dataset(&file, "lengths", integer(4), None, bytes)?;
        let n = lengths.shape()?[0];
        if n == 0 {
            bail!("native quant HDF5 contains no transcripts");
        }
        let offsets = dataset(
            &file,
            "ids_offsets",
            integer(8),
            Some(n.checked_add(1).context("quant shape overflow")?),
            bytes,
        )?;
        let ids = dataset(&file, "ids_bytes", integer(1), None, bytes)?;
        let identifier_bytes = ids.shape()?[0];
        if identifier_bytes < n
            || identifier_bytes
                > n.checked_mul(MAX_ID_BYTES as u64)
                    .context("identifier size overflow")?
        {
            bail!("invalid native quant identifier byte count");
        }
        if offsets.read_u64_rows(0, 1)? != [0] || offsets.read_u64_rows(n, 1)? != [identifier_bytes]
        {
            bail!("invalid native quant identifier endpoints");
        }
        Ok(Self {
            shape: QuantShape {
                transcripts: n,
                identifier_bytes,
            },
            offsets,
            ids,
            lengths,
            effective: dataset(&file, "eff_lengths", float(), Some(n), bytes)?,
            counts: dataset(&file, "est_counts", float(), Some(n), bytes)?,
            tpm: dataset(&file, "tpm", float(), Some(n), bytes)?,
        })
    }

    pub fn shape(&self) -> QuantShape {
        self.shape
    }

    pub fn visit(
        &self,
        check: &impl Fn() -> Result<()>,
        mut row: impl FnMut(QuantRow) -> Result<()>,
    ) -> Result<()> {
        let mut previous_end = 0;
        for start in (0..self.shape.transcripts).step_by(ROW_WINDOW as usize) {
            check()?;
            let n = ROW_WINDOW.min(self.shape.transcripts - start);
            let offsets = self.offsets.read_u64_rows(start, n + 1)?;
            let lengths = self.lengths.read_u32_rows(start, n)?;
            let effective = self.effective.read_f64_rows(start, n)?;
            let counts = self.counts.read_f64_rows(start, n)?;
            let tpm = self.tpm.read_f64_rows(start, n)?;
            if offsets[0] != previous_end {
                bail!("discontinuous native quant identifiers");
            }
            for i in 0..n as usize {
                check()?;
                let (lo, hi) = (offsets[i], offsets[i + 1]);
                let size = hi
                    .checked_sub(lo)
                    .context("native quant identifiers are not monotonic")?;
                if size == 0 || size > MAX_ID_BYTES as u64 || hi > self.shape.identifier_bytes {
                    bail!("native quant identifier exceeds its bounded span");
                }
                let id = String::from_utf8(self.ids.read_u8_rows(lo, size)?)?;
                validate_id(&id)?;
                validate_values(lengths[i] as f64, effective[i], counts[i], tpm[i])?;
                row(QuantRow {
                    target_id: id,
                    length: lengths[i] as f64,
                    eff_length: effective[i],
                    est_counts: counts[i],
                    tpm: tpm[i],
                })?;
            }
            previous_end = offsets[n as usize];
        }
        Ok(())
    }

    /// Text is an explicit projection; f64 Display round-trips the stored values.
    pub fn export(
        &self,
        output: impl Write,
        delimiter: u8,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        let mut writer = csv::WriterBuilder::new()
            .delimiter(delimiter)
            .from_writer(output);
        writer.write_record(["target_id", "length", "eff_length", "est_counts", "tpm"])?;
        self.visit(check, |row| {
            writer.write_record([
                row.target_id,
                row.length.to_string(),
                row.eff_length.to_string(),
                row.est_counts.to_string(),
                row.tpm.to_string(),
            ])?;
            Ok(())
        })?;
        writer.flush()?;
        Ok(())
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

pub(crate) fn integer(size: u32) -> Datatype {
    Datatype::FixedPoint(match size {
        1 => FixedPointType::u8(),
        4 => FixedPointType::u32(),
        8 => FixedPointType::u64(),
        _ => unreachable!("RNAA schemas only use u8, u32 and u64 integer datasets"),
    })
}
pub(crate) fn float() -> Datatype {
    Datatype::FloatingPoint(FloatingPointType::ieee754_binary64(
        DatatypeByteOrder::LittleEndian,
    ))
}

fn dataset(
    file: &hdf5_pure::File,
    name: &str,
    datatype: Datatype,
    count: Option<u64>,
    file_bytes: u64,
) -> Result<Dataset> {
    let dataset = file
        .dataset(name)
        .with_context(|| format!("missing native quant dataset {name}"))?;
    let shape = dataset.shape()?;
    if dataset.datatype()? != datatype
        || shape.len() != 1
        || count.is_some_and(|n| shape[0] != n)
        || !dataset.filters()?.is_empty()
    {
        bail!("unsupported type, shape or filters for native quant dataset {name}");
    }
    let expected = shape[0]
        .checked_mul(datatype.type_size() as u64)
        .context("native quant dataset size overflow")?;
    match dataset.layout()? {
        Layout::Contiguous {
            address: Some(address),
            size,
        } if size == expected
            && address
                .checked_add(size)
                .is_some_and(|end| end <= file_bytes) => {}
        _ => bail!(
            "native quant dataset {name} must have allocated contiguous storage within the file"
        ),
    }
    Ok(dataset)
}

#[cfg(test)]
mod tests;
