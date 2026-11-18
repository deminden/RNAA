//! Native DE numerical tables, with consumed-byte authentication before export.
use anyhow::{Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_formats::table_h5::{TableKind, TableReader};
use std::{io::Write, path::Path};

pub fn is_hdf5(input: &ManifestArtifact) -> bool {
    matches!(
        input.kind.as_str(),
        "DE_TABLE"
            | "SIZE_FACTORS"
            | "COUNTS"
            | "NORM_COUNTS"
            | "VST"
            | "ADJUSTED_MATRIX"
            | "CORR_DENSE"
    ) && Path::new(&input.path)
        .extension()
        .is_some_and(|ext| ext == "h5")
}

/// Inspect native table layout without allocating decoded labels or values.
/// Caller admits the complete private disk copy and bounded HDF5 metadata.
pub fn inspect_hdf5_checked(
    input: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<rnaa_formats::table_h5::TableShape> {
    Ok(TableReader::from_frozen_file(crate::frozen_hdf5::freeze(input, check)?)?.shape())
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
    if !matches!(input.kind.as_str(), "DE_TABLE" | "SIZE_FACTORS") {
        return export_matrix_hdf5(input, output, delimiter, annotated, check);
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

/// Native DE matrices/tables embed annotations; adjusted/dense matrices do not.
pub fn annotated_projection(input: &ManifestArtifact) -> bool {
    is_hdf5(input)
        && matches!(
            input.kind.as_str(),
            "DE_TABLE" | "COUNTS" | "NORM_COUNTS" | "VST"
        )
}
/// Native sample matrices that have an AnnData projection.
pub fn h5ad_projection(input: &ManifestArtifact) -> bool {
    is_hdf5(input)
        && matches!(
            input.kind.as_str(),
            "COUNTS" | "NORM_COUNTS" | "VST" | "ADJUSTED_MATRIX"
        )
}

/// Write a native sample matrix as AnnData (samples x genes). The file is
/// built in memory: about three times `genes x samples x 8` bytes, which the
/// export's `32 x largest source` allowance covers (sources hold at least four
/// bytes per cell).
pub fn export_h5ad(
    input: &ManifestArtifact,
    output: impl Write,
    check: &impl Fn() -> Result<()>,
) -> Result<(u64, u64)> {
    use rnaa_formats::matrix_h5::MatrixKind;
    if !h5ad_projection(input) {
        bail!(
            "only native counts, normalized, vst and adjusted matrices have an AnnData projection"
        );
    }
    let reader = crate::matrix_io::open_hdf5(input, check)?;
    let expected = if input.kind == "COUNTS" {
        MatrixKind::Counts
    } else {
        MatrixKind::Expression
    };
    if reader.shape().kind != expected {
        bail!("native matrix kind differs from its registered artifact");
    }
    rnaa_formats::anndata::write_h5ad(&reader, output, check)
}

fn export_matrix_hdf5(
    input: &ManifestArtifact,
    output: impl Write,
    delimiter: u8,
    annotated: bool,
    check: &impl Fn() -> Result<()>,
) -> Result<(u64, u64)> {
    use rnaa_formats::matrix_h5::MatrixKind;
    let reader = crate::matrix_io::open_hdf5(input, check)?;
    let expected = match input.kind.as_str() {
        "COUNTS" => MatrixKind::Counts,
        "CORR_DENSE" => MatrixKind::DenseCorrelation,
        _ => MatrixKind::Expression,
    };
    let shape = reader.shape();
    if shape.kind != expected {
        bail!("native matrix kind differs from its registered artifact");
    }
    reader.export(output, delimiter, annotated, check)?;
    Ok((
        shape.rows,
        shape.columns + 1 + if annotated { 2 } else { 0 },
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
