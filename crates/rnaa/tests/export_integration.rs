use crate::support;
use rnaa_core::{ProjectConfig, util::compute_sha256};
use std::{
    fs,
    path::{Path, PathBuf},
};
use support::native::{command, setup, success};

struct Worker(std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

fn exported(root: &Path, args: &[&str]) -> PathBuf {
    let result = command(root, args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    PathBuf::from(
        String::from_utf8(result.stdout)
            .unwrap()
            .lines()
            .find_map(|line| line.strip_prefix("export\t"))
            .unwrap(),
    )
}

fn rows(path: &Path, delimiter: u8) -> Vec<csv::ByteRecord> {
    let bytes = if path.extension().is_some_and(|ext| ext == "h5") {
        let source = rnaa_core::ManifestArtifact::snapshot("MATRIX", path).unwrap();
        let reader = rnaa_stages::matrix_io::open_hdf5(&source, &|| Ok(())).unwrap();
        let mut bytes = Vec::new();
        reader
            .export(&mut bytes, delimiter, false, &|| Ok(()))
            .unwrap();
        bytes
    } else {
        fs::read(path).unwrap()
    };
    csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .has_headers(false)
        .from_reader(bytes.as_slice())
        .byte_records()
        .map(|row| row.unwrap())
        .collect()
}

#[test]
fn h5ad_export_projects_sample_matrices_as_anndata_and_refuses_tables() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let _ = setup(root);
    success(root, &["normalize"]);
    for what in ["counts", "vst"] {
        let text = exported(root, &["export", "--what", what]);
        let h5ad = exported(root, &["export", "--what", what, "--format", "h5ad"]);
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(h5ad.join("export-manifest.json")).unwrap()).unwrap();
        let entry = manifest["files"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["output"].as_str().unwrap().ends_with(".h5ad"))
            .unwrap()
            .clone();
        let relative = entry["output"].as_str().unwrap();
        let table = rows(&text.join(relative.replace(".h5ad", ".tsv")), b'\t');
        let file = hdf5_pure::File::from_bytes(fs::read(h5ad.join(relative)).unwrap()).unwrap();
        let samples = table[0]
            .iter()
            .skip(1)
            .map(|s| String::from_utf8(s.to_vec()).unwrap())
            .collect::<Vec<_>>();
        let genes = table[1..]
            .iter()
            .map(|row| String::from_utf8(row[0].to_vec()).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(
            file.dataset("obs/_index").unwrap().read_string().unwrap(),
            samples
        );
        assert_eq!(
            file.dataset("var/_index").unwrap().read_string().unwrap(),
            genes
        );
        let x = file.dataset("X").unwrap();
        assert_eq!(
            x.shape().unwrap(),
            [samples.len() as u64, genes.len() as u64]
        );
        let values: Vec<f64> = if what == "counts" {
            x.read_u32().unwrap().into_iter().map(f64::from).collect()
        } else {
            x.read_f64().unwrap()
        };
        for (g, row) in table[1..].iter().enumerate() {
            for (s, field) in row.iter().skip(1).enumerate() {
                let expected: f64 = std::str::from_utf8(field).unwrap().parse().unwrap();
                assert_eq!(values[s * genes.len() + g], expected, "{what} {g} {s}");
            }
        }
        assert_eq!(entry["rows"], genes.len());
    }
    for what in ["de", "all", "correlation"] {
        let refused = command(root, &["export", "--what", what, "--format", "h5ad"]);
        assert!(!refused.status.success());
        assert!(String::from_utf8_lossy(&refused.stderr).contains("--format h5ad"));
    }
}

#[path = "export_integration/current.rs"]
mod current;
#[path = "export_integration/custom_matrix.rs"]
mod custom_matrix;
#[path = "export_integration/publication.rs"]
mod publication;

#[path = "export_integration/biotype.rs"]
mod biotype;
