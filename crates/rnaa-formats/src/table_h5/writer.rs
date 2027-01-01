use super::{OVERHEAD, TableKind};
use crate::{hdf_output, matrix::validate_unique_ids};
use anyhow::{Context, Result, bail};
use hdf5_pure::FileBuilder;
use rnaa_runtime::Fence;
use std::io::Write;

/// Borrow identifiers, annotations and the numerical engine's result rows. Only
/// the compact output columns are buffered; no second matrix or decimal table.
/// Size factors must be positive/finite. Result values, including any IEEE
/// nonfinite values supplied by the engine, are preserved without new policies.
pub struct TableValues<'a> {
    pub kind: TableKind,
    pub ids: &'a [&'a str],
    pub annotations: Option<&'a [(&'a str, &'a str)]>,
    /// How a contrast is estimated; a column of exported tables.
    pub estimability: Option<&'a str>,
    /// Whether a transcript table also has the columns of [`super::STAGEWISE`].
    pub stagewise: bool,
    pub value: &'a dyn Fn(usize, usize) -> Option<f64>,
}

pub fn write(output: impl Write, values: TableValues<'_>, fence: &Fence<'_>) -> Result<()> {
    if values.ids.is_empty()
        || values
            .annotations
            .is_some_and(|a| a.len() != values.ids.len())
        || (values.kind == TableKind::SizeFactors && values.annotations.is_some())
        || (values.kind != TableKind::TranscriptResults && values.stagewise)
    {
        bail!("invalid native HDF5 table dimensions or annotations");
    }
    validate_unique_ids(
        values.ids.iter().copied(),
        || anyhow::anyhow!("native HDF5 table contains duplicate or empty row IDs"),
        fence,
    )?;
    let n = values.ids.len() as u64;
    let mut file = FileBuilder::new();
    file.create_dataset("rnaa_table_schema")
        .with_data::<u32>(&[1]);
    file.create_dataset("kind")
        .with_data::<u32>(&[values.kind.tag()]);
    file.create_dataset("annotations")
        .with_data::<u32>(&[u32::from(values.annotations.is_some())]);
    if let Some(estimability) = values.estimability {
        file.create_dataset(super::ESTIMABILITY)
            .with_data::<u8>(estimability.as_bytes());
    }
    let mut payload = hdf_output::add_strings(
        &mut file,
        "ids",
        hdf_output::Packing::None,
        values.ids.iter().copied().map(Ok),
        fence,
    )?;
    if let Some(annotations) = values.annotations {
        for (name, column) in [("symbols", 0), ("biotypes", 1)] {
            let labels = annotations
                .iter()
                .map(|&(symbol, biotype)| Ok([symbol, biotype][column]));
            payload = payload
                .checked_add(hdf_output::add_strings(
                    &mut file,
                    name,
                    hdf_output::Packing::None,
                    labels,
                    fence,
                )?)
                .context("table size overflow")?;
        }
    }
    let stagewise = super::STAGEWISE.iter().filter(|_| values.stagewise);
    for (column, name) in values.kind.columns().iter().chain(stagewise).enumerate() {
        let mut numbers = Vec::with_capacity(values.ids.len());
        let mut validity = Vec::with_capacity(values.ids.len());
        for row in 0..values.ids.len() {
            fence.check()?;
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
        file.create_dataset(name).with_data::<f64>(&numbers);
        file.create_dataset(&format!("{name}_valid"))
            .with_data::<u8>(&validity);
        payload = n
            .checked_mul(9)
            .and_then(|size| payload.checked_add(size))
            .context("table size overflow")?;
    }
    let limit = payload
        .checked_add(OVERHEAD)
        .context("table size overflow")?;
    hdf_output::finish(
        file,
        output,
        Some((limit, "native HDF5 table exceeds its output limit")),
        fence,
    )
}
