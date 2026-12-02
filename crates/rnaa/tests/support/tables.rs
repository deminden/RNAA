//! Inspect canonical native results through the actual text projection boundary.
use rnaa_formats::delimited::Tables;
use serde::de::DeserializeOwned;
use std::{
    fs,
    fs::File,
    io::Cursor,
    path::{Path, PathBuf},
};

pub fn append_tsv_column<'a>(path: &Path, column: impl Fn(usize) -> &'a str) -> String {
    use std::fmt::Write as _;

    let original = fs::read_to_string(path).unwrap();
    let mut expanded = String::new();
    for (index, line) in original.lines().enumerate() {
        writeln!(expanded, "{line}\t{}", column(index)).unwrap();
    }
    fs::write(path, &expanded).unwrap();
    expanded
}

#[track_caller]
pub fn assert_sha256(field: &serde_json::Value) {
    assert!(
        field.as_str().is_some_and(|digest| {
            digest.len() == 64 && digest.as_bytes().iter().all(u8::is_ascii_hexdigit)
        }),
        "expected a SHA-256 digest, got {field}"
    );
}

pub fn tsv_reader() -> csv::ReaderBuilder {
    let mut reader = csv::ReaderBuilder::new();
    reader.delimiter(b'\t');
    reader
}

pub fn read_count_table(counts: &[u8]) -> (Vec<String>, Vec<csv::StringRecord>) {
    let mut reader = tsv_reader().from_reader(counts);
    let samples = reader
        .headers()
        .unwrap()
        .iter()
        .skip(1)
        .map(str::to_owned)
        .collect();
    let rows = reader.records().map(Result::unwrap).collect();
    (samples, rows)
}

#[track_caller]
pub fn read_json<T: DeserializeOwned>(path: impl AsRef<Path>) -> T {
    let path = path.as_ref();
    let bytes =
        fs::read(path).unwrap_or_else(|error| panic!("could not read {}: {error}", path.display()));
    serde_json::from_slice(&bytes)
        .unwrap_or_else(|error| panic!("invalid JSON in {}: {error}", path.display()))
}

#[track_caller]
pub fn quant_manifest<T: DeserializeOwned>(paths: &rnaa_storage::ProjectPaths, run: &str) -> T {
    read_json(quant_manifest_path(paths, run))
}

pub fn quant_manifest_path(paths: &rnaa_storage::ProjectPaths, run: &str) -> PathBuf {
    paths.quant_run_dir(run).join("rnaa_quant_manifest.json")
}

#[track_caller]
pub fn quant_run_info<T: DeserializeOwned>(paths: &rnaa_storage::ProjectPaths, run: &str) -> T {
    read_json(paths.quant_run_dir(run).join("run_info.json"))
}

pub fn de_table(path: &Path) -> csv::Reader<Cursor<Vec<u8>>> {
    let source = rnaa_storage::ManifestArtifact::snapshot("DE_TABLE", path).unwrap();
    let mut bytes = Vec::new();
    rnaa_stages::analysis_tables::export_hdf5(
        &source,
        Tables::single(&mut bytes, b'\t', false),
        &rnaa_storage::Fence::never(),
    )
    .unwrap();
    tsv_reader().from_reader(Cursor::new(bytes))
}

pub use rnaa_formats::matrix::fixture::read_matrix as matrix;
pub fn export_matrix(input: impl AsRef<Path>, output: impl AsRef<Path>) -> anyhow::Result<()> {
    let fence = &rnaa_storage::Fence::never();
    let reader = rnaa_formats::matrix_h5::MatrixReader::open(File::open(input)?, None, fence)?;
    reader.export(Tables::single(File::create(output)?, b'\t', false), fence)
}
