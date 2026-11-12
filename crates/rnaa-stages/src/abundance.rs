//! Explicit native-HDF5 / legacy-or-external-TSV import boundary.
use anyhow::{Context, Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_formats::quant_h5::{QuantReader, QuantRow, QuantShape};
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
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

/// Copy into an anonymous private file while authenticating the actual consumed
/// stream. Hashing a mutable path only before/after random-access parsing is
/// insufficient: transient corrupt bytes could influence a fit and be restored.
fn freeze(input: &ManifestArtifact, check: &impl Fn() -> Result<()>) -> Result<File> {
    let mut output = tempfile::tempfile()?;
    let mut reader = input.reader_checked(check)?;
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        check()?;
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        output.write_all(&buffer[..n])?;
    }
    reader.finish()?;
    check()?;
    output.seek(SeekFrom::Start(0))?;
    Ok(output)
}

pub fn inspect_hdf5(
    input: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<QuantShape> {
    let reader = QuantReader::from_frozen_file(freeze(input, check)?)?;
    check()?;
    Ok(reader.shape())
}

pub(crate) fn visit(
    path: &Path,
    expected: Option<&[ManifestArtifact]>,
    check: &impl Fn() -> Result<()>,
    mut row: impl FnMut(QuantRow) -> Result<()>,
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
    let file = freeze(input, check)?;
    if is_hdf5(path) {
        QuantReader::from_frozen_file(file)?.visit(check, row)
    } else {
        let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_reader(file);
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
        Ok(())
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
