//! Explicit native-HDF5 / legacy-or-external-TSV import boundary.
use crate::frozen_hdf5::freeze;
use anyhow::{Context, Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_formats::quant_h5::{QuantReader, QuantRow, QuantShape};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

/// Old sealed native generations and explicitly declared external quantifications
/// retain their TSV contract. A missing TSV is never reconstructed from historical
/// kallisto HDF5, whose schema does not store the original TPM values.
pub fn path_for_run(dir: &Path) -> PathBuf {
    if dir.join("rnaa_quant_import.json").exists() || dir.join("abundance.tsv").exists() {
        dir.join("abundance.tsv")
    } else {
        dir.join("abundance.h5")
    }
}

pub fn is_hdf5(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext == "h5")
}

pub fn inspect_hdf5(
    input: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<QuantShape> {
    let reader = QuantReader::from_frozen_file(freeze(input, check)?)?;
    check()?;
    Ok(reader.shape())
}

pub(crate) fn visit_with_sources(
    path: &Path,
    expected: Option<&[ManifestArtifact]>,
    sources: &impl crate::abundance_source::AbundanceSources,
    check: &impl Fn() -> Result<()>,
    row: impl FnMut(QuantRow) -> Result<()>,
) -> Result<()> {
    let captured;
    let input = if let Some(inputs) = expected {
        inputs
            .iter()
            .find(|input| Path::new(&input.path) == path)
            .context("abundance input is absent from the frozen scientific request")?
    } else {
        captured = ManifestArtifact::snapshot_checked("ABUNDANCE", path, check)?;
        &captured
    };
    let source = sources.source(input)?;
    if source.identity() != input {
        bail!("abundance resolver changed the frozen scientific witness");
    }
    source.visit(check, row)
}

pub(crate) fn visit_original(
    input: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
    mut row: impl FnMut(QuantRow) -> Result<()>,
) -> Result<()> {
    let path = Path::new(&input.path);
    if is_hdf5(path) {
        QuantReader::from_frozen_file(freeze(input, check)?)?.visit(check, row)
    } else {
        // Sequential text: authenticate exactly the bytes the parser consumes.
        let source = input.reader_checked(check)?;
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(source);
        let header = reader.headers()?;
        let required = ["target_id", "eff_length", "est_counts", "tpm"]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>();
        let fields = header.iter().collect::<std::collections::BTreeSet<_>>();
        if fields.len() != header.len()
            || !required.is_subset(&fields)
            || fields
                .iter()
                .any(|field| !required.contains(field) && *field != "length")
        {
            bail!(
                "invalid or duplicate abundance columns in {}",
                path.display()
            );
        }
        for value in reader.deserialize::<QuantRow>() {
            check()?;
            row(value.with_context(|| format!("invalid abundance row in {}", path.display()))?)?;
        }
        reader.into_inner().finish()
    }
}

/// Generate an interchange table without adding it to a native count generation.
pub fn export_hdf5(
    input: &ManifestArtifact,
    output: impl Write,
    delimiter: u8,
    check: &impl Fn() -> Result<()>,
) -> Result<u64> {
    let reader = QuantReader::from_frozen_file(freeze(input, check)?)?;
    reader.export(output, delimiter, check)?;
    Ok(reader.shape().transcripts)
}

#[cfg(test)]
mod tests;
