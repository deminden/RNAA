use super::{OVERHEAD, READ_BYTES, TableKind, WINDOW};
use anyhow::{Context, Result, bail};
use hdf5_pure::FileBuilder;
use std::{collections::BTreeSet, io::Write};

/// Borrow identifiers, annotations and the numerical engine's result rows. Only
/// the compact output columns are buffered; no second matrix or decimal table.
/// Size factors must be positive/finite. Result values, including any IEEE
/// nonfinite values supplied by the engine, are preserved without new policies.
pub struct TableValues<'a> {
    pub kind: TableKind,
    pub ids: &'a [&'a str],
    pub annotations: Option<&'a [(&'a str, &'a str)]>,
    pub value: &'a dyn Fn(usize, usize) -> Option<f64>,
}

pub fn write(
    output: impl Write,
    values: TableValues<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if values.ids.is_empty()
        || values
            .annotations
            .is_some_and(|a| a.len() != values.ids.len())
        || (values.kind == TableKind::SizeFactors && values.annotations.is_some())
    {
        bail!("invalid native HDF5 table dimensions or annotations");
    }
    let mut unique = BTreeSet::new();
    for id in values.ids {
        check()?;
        if id.trim().is_empty() || !unique.insert(*id) {
            bail!("native HDF5 table contains duplicate or empty row IDs");
        }
    }
    drop(unique);
    let n = values.ids.len() as u64;
    let mut file = FileBuilder::new();
    file.create_dataset("rnaa_table_schema").with_u32_data(&[1]);
    file.create_dataset("kind")
        .with_u32_data(&[values.kind.tag()]);
    file.create_dataset("annotations")
        .with_u32_data(&[u32::from(values.annotations.is_some())]);
    let mut payload = add_strings(&mut file, "ids", values.ids.iter().copied(), check)?;
    if let Some(annotations) = values.annotations {
        payload = payload
            .checked_add(add_strings(
                &mut file,
                "symbols",
                annotations.iter().map(|a| a.0),
                check,
            )?)
            .context("table size overflow")?;
        payload = payload
            .checked_add(add_strings(
                &mut file,
                "biotypes",
                annotations.iter().map(|a| a.1),
                check,
            )?)
            .context("table size overflow")?;
    }
    for (column, name) in values.kind.columns().iter().enumerate() {
        let mut numbers = Vec::with_capacity(values.ids.len());
        let mut validity = Vec::with_capacity(values.ids.len());
        for row in 0..values.ids.len() {
            if row.is_multiple_of(WINDOW as usize) {
                check()?;
            }
            let value = (values.value)(row, column);
            if (values.kind.required(column) && value.is_none())
                || (values.kind == TableKind::SizeFactors
                    && value.is_some_and(|v| !v.is_finite() || v <= 0.0))
            {
                bail!("invalid required value in native HDF5 column {name}");
            }
            validity.push(u8::from(value.is_some()));
            numbers.push(value.unwrap_or(0.0));
        }
        file.create_dataset(name).with_f64_data(&numbers);
        file.create_dataset(&format!("{name}_valid"))
            .with_u8_data(&validity);
        payload = n
            .checked_mul(9)
            .and_then(|size| payload.checked_add(size))
            .context("table size overflow")?;
    }
    let limit = payload
        .checked_add(OVERHEAD)
        .context("table size overflow")?;
    check()?;
    file.finish_to(CheckedOutput {
        output,
        remaining: limit,
        check,
    })?;
    check()
}

fn add_strings<'a>(
    file: &mut FileBuilder,
    name: &str,
    strings: impl Iterator<Item = &'a str>,
    check: &impl Fn() -> Result<()>,
) -> Result<u64> {
    let mut offsets = vec![0_u64];
    let mut bytes = Vec::new();
    for string in strings {
        check()?;
        for part in string.as_bytes().chunks(READ_BYTES as usize) {
            check()?;
            bytes.extend_from_slice(part);
        }
        offsets.push(bytes.len().try_into()?);
    }
    let size = (offsets.len() as u64)
        .checked_mul(8)
        .and_then(|n| n.checked_add(bytes.len() as u64))
        .context("table string size overflow")?;
    file.create_dataset(&format!("{name}_offsets"))
        .with_u64_data(&offsets);
    file.create_dataset(&format!("{name}_bytes"))
        .with_u8_data(&bytes);
    Ok(size)
}

struct CheckedOutput<'a, W, C> {
    output: W,
    remaining: u64,
    check: &'a C,
}
impl<W: Write, C: Fn() -> Result<()>> Write for CheckedOutput<'_, W, C> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        (self.check)().map_err(std::io::Error::other)?;
        if bytes.len() as u64 > self.remaining {
            return Err(std::io::Error::other(
                "native HDF5 table exceeds its output limit",
            ));
        }
        let n = self
            .output
            .write(&bytes[..bytes.len().min(READ_BYTES as usize)])?;
        self.remaining -= n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.output.flush()
    }
}
