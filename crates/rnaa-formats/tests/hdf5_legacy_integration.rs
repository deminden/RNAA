//! Read retained payloads written by the pinned pre-upgrade 0.47 producer.
use anyhow::Result;
use rnaa_formats::{
    matrix_h5::{MatrixKind, MatrixReader},
    quant_h5::QuantReader,
    table_h5::{TableKind, TableReader},
};
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{Seek, SeekFrom, Write},
    path::PathBuf,
};
fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/hdf5-0.47")
}
fn digest(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}
fn fixture_bytes(name: &str) -> Result<Vec<u8>> {
    let root = root();
    let metadata: serde_json::Value =
        serde_json::from_slice(&std::fs::read(root.join("provenance.json"))?)?;
    assert_eq!(metadata["producer"]["hdf5_pure_version"], "0.47.0");
    let generator = std::fs::read(root.join("generate.rs"))?;
    assert_eq!(digest(&generator), metadata["producer"]["generator_sha256"]);
    let bytes = std::fs::read(root.join(name))?;
    assert_eq!(
        bytes.len() as u64,
        metadata["files"][name]["bytes"].as_u64().unwrap()
    );
    assert_eq!(digest(&bytes), metadata["files"][name]["sha256"]);
    Ok(bytes)
}
fn frozen(name: &str) -> Result<File> {
    let bytes = fixture_bytes(name)?;
    let mut file = tempfile::tempfile()?;
    file.write_all(&bytes)?;
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}
#[test]
fn retained_quant_values_and_utf8_ids_keep_exact_bits() -> Result<()> {
    let reader = QuantReader::from_frozen_file(frozen("quant.h5")?)?;
    assert_eq!(reader.shape().transcripts, 3);
    let mut rows = Vec::new();
    reader.visit(&|| Ok(()), |row| {
        rows.push(row);
        Ok(())
    })?;
    let counts = [2.5000000000000004_f64, 1e-200, 0.0];
    let tpm = [999999.9999999999_f64, 1e-190, 0.0];
    let effective = [800.1234567890123_f64, 1800.0, 0.0];
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.target_id, ["txα", "tx2", "tx0"][i]);
        assert_eq!(row.est_counts.to_bits(), counts[i].to_bits());
        assert_eq!(row.tpm.to_bits(), tpm[i].to_bits());
        assert_eq!(row.eff_length.to_bits(), effective[i].to_bits());
    }
    Ok(())
}
#[test]
fn retained_chunked_integer_and_expression_matrices_preserve_axes_and_values() -> Result<()> {
    for (name, kind, values) in [
        (
            "counts.h5",
            MatrixKind::Counts,
            [0.0_f64, 1.0, 4294967295.0, 3.0, 4.0, 5.0],
        ),
        (
            "expression.h5",
            MatrixKind::Expression,
            [-0.0_f64, 1e-200, -123.45678901234567, 4.0, 5.5, -9.0],
        ),
    ] {
        let reader = MatrixReader::from_frozen_file(frozen(name)?, &|| Ok(()))?;
        assert_eq!(reader.shape().kind, kind);
        assert_eq!((reader.shape().rows, reader.shape().columns), (2, 3));
        assert_eq!(reader.row_id(1, &|| Ok(()))?, "gλ");
        assert_eq!(
            reader.columns(&|| Ok(()))?,
            ["sampleA", "sampleB", "sampleλ"]
        );
        for (actual, expected) in reader.read_cells(0, 6, &|| Ok(()))?.into_iter().zip(values) {
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
    }
    Ok(())
}
#[test]
fn retained_de_masks_annotations_signed_zero_and_size_factors_remain_exportable() -> Result<()> {
    let reader = TableReader::from_frozen_file(frozen("de-results.h5")?)?;
    assert_eq!(reader.shape().kind, TableKind::DeResults);
    let mut bytes = Vec::new();
    reader.export(&mut bytes, b'\t', true, &|| Ok(()))?;
    assert_eq!(bytes, fixture_bytes("de-results.tsv")?);
    let rows = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(&bytes[..])
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(&rows[0][0], "g\t1");
    assert_eq!(&rows[0][1], "symbol\nline");
    assert_eq!(&rows[1][2], "lncRNA");
    assert_eq!(rows[0][4].parse::<f64>()?.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(&rows[0][7], "");
    assert_eq!(&rows[1][8], "");
    assert!(rows[1][5].parse::<f64>()?.is_nan());
    let raw = hdf5_pure::File::open(root().join("de-results.h5"))?;
    assert_eq!(
        raw.dataset("lfcSE")?.read_f64_rows(1, 1)?[0].to_bits(),
        0x7ff8000000001234
    );
    let factors = TableReader::from_frozen_file(frozen("size-factors.h5")?)?;
    assert_eq!(factors.shape().kind, TableKind::SizeFactors);
    let mut bytes = Vec::new();
    factors.export(&mut bytes, b',', false, &|| Ok(()))?;
    assert_eq!(bytes, fixture_bytes("size-factors.csv")?);
    let rows = csv::Reader::from_reader(&bytes[..])
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(
        rows[0][1].parse::<f64>()?.to_bits(),
        1.0000000000000002_f64.to_bits()
    );
    assert_eq!(&rows[1][0], "sampleλ");
    assert_eq!(rows[1][1].parse::<f64>()?.to_bits(), 0.8_f64.to_bits());
    Ok(())
}
