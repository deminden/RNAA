use anyhow::{Context, Result};
use rnaa_formats::delimited::Tables;
use rnaa_stages::analysis_tables::{TextTableReader, export_hdf5};
use rnaa_storage::{Fence, ManifestArtifact};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};
pub fn reference(name: &str) -> Result<PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/scientific")
        .join(name);
    let metadata: serde_json::Value =
        serde_json::from_slice(&fs::read(root.join("provenance.json"))?)?;
    assert_eq!(metadata["schema_version"], 1);
    if let Some(generator) = metadata["generator"]["path"].as_str() {
        assert_eq!(
            Some(
                rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(
                    &root
                        .parent()
                        .context("reference parent missing")?
                        .join(generator)
                )?
                .as_str()
            ),
            metadata["generator"]["sha256"].as_str(),
            "reference generator integrity"
        );
    }
    if let Some(inputs) = metadata["generator"]["inputs"].as_object() {
        for (path, expected) in inputs {
            let input = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../..")
                .join(path);
            assert_eq!(
                Some(
                    rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&input)?
                        .as_str()
                ),
                expected["sha256"].as_str(),
                "oracle generator input integrity: {path}"
            );
        }
    }
    for (file, proof) in metadata["files"]
        .as_object()
        .context("reference files missing")?
    {
        let observed =
            rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&root.join(file))?;
        assert_eq!(
            Some(observed.as_str()),
            proof["sha256"].as_str(),
            "reference file integrity: {file}"
        );
    }
    Ok(root)
}
pub fn read_edge_tsv(path: &Path) -> Result<Vec<u8>> {
    let source = ManifestArtifact::snapshot("CORR_EDGES", path)?;
    let fence = Fence::never();
    let mut input = TextTableReader::open(&source, &fence)?;
    let mut bytes = Vec::new();
    std::io::copy(&mut input, &mut bytes)?;
    input.finish()?;
    Ok(bytes)
}

pub fn read_table(path: &Path) -> Result<Vec<BTreeMap<String, String>>> {
    let input: Box<dyn std::io::Read> = if path.extension().is_some_and(|ext| ext == "h5") {
        let name = path.file_stem().and_then(|name| name.to_str());
        let bytes = if name.is_some_and(|name| name.starts_with("edges_")) {
            read_edge_tsv(path)?
        } else {
            let kind = match name {
                Some("size_factors") => "SIZE_FACTORS",
                Some("gene_counts") => "COUNTS",
                Some("gene_norm_counts") => "NORM_COUNTS",
                Some("vst") => "VST",
                Some("corr_dense") => "CORR_DENSE",
                _ => "DE_TABLE",
            };
            let source = ManifestArtifact::snapshot(kind, path)?;
            let mut bytes = Vec::new();
            export_hdf5(
                &source,
                Tables::single(&mut bytes, b'\t', false),
                &Fence::never(),
            )?;
            bytes
        };
        Box::new(std::io::Cursor::new(bytes))
    } else {
        Box::new(fs::File::open(path)?)
    };
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(input);
    let header = reader.headers()?.clone();
    reader
        .records()
        .map(|row| {
            let row = row?;
            Ok(header
                .iter()
                .zip(&row)
                .map(|(key, value)| (key.into(), value.into()))
                .collect())
        })
        .collect()
}
pub fn assert_close(actual: f64, expected: f64, absolute: f64, relative: f64, label: &str) {
    let limit = absolute + relative * expected.abs();
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= limit,
        "{label}: actual={actual:.17e}, expected={expected:.17e}, error={:.3e}, allowed={limit:.3e}",
        (actual - expected).abs()
    );
}

pub(super) struct Lcg(pub u64);
impl Lcg {
    pub(super) fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
    pub(super) fn below(&mut self, n: usize) -> usize {
        (self.next() * n as f64) as usize % n
    }
}
