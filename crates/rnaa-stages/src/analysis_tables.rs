//! Native DE numerical tables, with consumed-byte authentication before export.
use anyhow::{Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_formats::table_h5::{TableKind, TableReader};
use std::{io::Write, path::Path};

pub fn is_hdf5(input: &ManifestArtifact) -> bool {
    matches!(input.kind.as_str(), "DE_TABLE" | "SIZE_FACTORS")
        && Path::new(&input.path)
            .extension()
            .is_some_and(|ext| ext == "h5")
}

/// The caller reserves the complete private input copy plus bounded HDF5 parsing
/// and decoded label memory. Text is written only to the supplied export stream.
pub fn export_hdf5(
    input: &ManifestArtifact,
    output: impl Write,
    delimiter: u8,
    annotated: bool,
    check: &impl Fn() -> Result<()>,
) -> Result<(u64, u64)> {
    if !is_hdf5(input) {
        bail!("unsupported native analysis table artifact");
    }
    let reader = TableReader::from_frozen_file(crate::frozen_hdf5::freeze(input, check)?)?;
    let shape = reader.shape();
    let expected = if input.kind == "DE_TABLE" {
        TableKind::DeResults
    } else {
        TableKind::SizeFactors
    };
    if shape.kind != expected {
        bail!("native HDF5 table kind differs from its registered artifact");
    }
    reader.export(output, delimiter, annotated, check)?;
    Ok((
        shape.rows,
        1 + shape.kind.columns().len() as u64 + if annotated { 2 } else { 0 },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_formats::table_h5::{TableValues, write};
    #[test]
    fn registered_kind_and_consumed_bytes_are_verified_before_projection() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("size_factors.h5");
        write(
            std::fs::File::create(&path)?,
            TableValues {
                kind: TableKind::SizeFactors,
                ids: &["sample1"],
                annotations: None,
                value: &|_, _| Some(1.25),
            },
            &|| Ok(()),
        )?;
        let wrong_kind = ManifestArtifact::snapshot("DE_TABLE", &path)?;
        let mut output = Vec::new();
        assert!(export_hdf5(&wrong_kind, &mut output, b'\t', false, &|| Ok(())).is_err());
        assert!(output.is_empty());
        let input = ManifestArtifact::snapshot("SIZE_FACTORS", &path)?;
        let mut bytes = std::fs::read(&path)?;
        bytes[0] ^= 1;
        std::fs::write(&path, bytes)?;
        assert!(export_hdf5(&input, &mut output, b'\t', false, &|| Ok(())).is_err());
        assert!(output.is_empty());
        Ok(())
    }
}
