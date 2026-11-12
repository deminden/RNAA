//! Inspect canonical native results through the actual text projection boundary.
use std::{io::Cursor, path::Path};
pub fn de_table(path: &Path) -> csv::Reader<Cursor<Vec<u8>>> {
    let source = rnaa_core::ManifestArtifact::snapshot("DE_TABLE", path).unwrap();
    let mut bytes = Vec::new();
    rnaa_stages::analysis_tables::export_hdf5(&source, &mut bytes, b'\t', false, &|| Ok(()))
        .unwrap();
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(Cursor::new(bytes))
}
