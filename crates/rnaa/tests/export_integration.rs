use crate::support;
use rnaa_formats::delimited::Tables;
use rnaa_storage::{
    ProjectConfig,
    util::{Sha256, file_checksum},
};
use std::{
    fs,
    path::{Path, PathBuf},
};
use support::native::{command, setup, success};

fn exported(root: &Path, args: &[&str]) -> PathBuf {
    crate::support::commands::printed_directory(root, args, "export")
}

fn rows(path: &Path, delimiter: u8) -> Vec<csv::ByteRecord> {
    let bytes = if path.extension().is_some_and(|ext| ext == "h5") {
        let source = rnaa_storage::ManifestArtifact::snapshot("MATRIX", path).unwrap();
        let reader =
            rnaa_stages::matrix_io::open_hdf5(&source, &rnaa_storage::Fence::never()).unwrap();
        let mut bytes = Vec::new();
        reader
            .export(
                Tables::single(&mut bytes, delimiter, false),
                &rnaa_storage::Fence::never(),
            )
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
fn current_external_matrix_export_admits_the_header_and_detects_body_changes() -> anyhow::Result<()>
{
    use rnaa_storage::{config::Adjustment, error::Condition};
    use std::io::{Seek, SeekFrom, Write};
    use support::{commands::fails_with_condition, project::save_config};

    let temp = tempfile::tempdir()?;
    let root = temp.path();
    let (paths, db) = setup(root);
    let matrix = root.canonicalize()?.join("external.tsv");
    let mut out = std::io::BufWriter::new(fs::File::create(&matrix)?);
    write!(out, "gene_id")?;
    for sample in 0..8 {
        write!(out, "\tBIO{sample}")?;
    }
    writeln!(out)?;
    for gene in 0..26_000 {
        write!(out, "G{gene:05}")?;
        for sample in 0..8 {
            let value = (gene * (sample + 1) + sample * sample) % 997;
            write!(out, "\t{value:03}.0000000000000000000000000000000000000000")?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    drop(out);
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.corr.matrix = Some(matrix.clone());
    config.corr.adjust = Adjustment::Residualize;
    config.corr.model = "~ condition".into();
    config.corr.geneset = "topvar:32".parse()?;
    config.corr.output = "edges:topk=4".parse()?;
    save_config(&paths, &db, &config);
    success(root, &["corr"]);

    config.resources.memory_mb = 256;
    save_config(&paths, &db, &config);
    let command = &support::commands::EXPORT_CURRENT_CORRELATION;
    let output = exported(root, command);
    assert!(output.join("corr/edges_topk.tsv").is_file());
    let mut changed = fs::OpenOptions::new().write(true).open(&matrix)?;
    changed.seek(SeekFrom::End(-2))?;
    changed.write_all(b"1")?;
    drop(changed);
    fails_with_condition(root, command, Condition::InputChanged);
    assert!(output.join("export-manifest.json").is_file());
    Ok(())
}

#[test]
fn sealed_sparse_hdf5_exports_with_decoded_disk_allowance() -> anyhow::Result<()> {
    use hdf5_pure::{DeflateLevel, FileBuilder, MaxExtent};
    use rnaa_storage::{
        ArtifactKind,
        generations::{Generation, OutputGroup},
        jobs::{JobLease, JobOutcome, JobStage},
    };
    use support::project::{TestProject, artifact_record, save_config};

    let temp = tempfile::tempdir()?;
    let root = temp.path();
    let (paths, db, mut config) = TestProject::new(root).parts_with_config();
    config.resources.pool_root = root.join("pool").display().to_string();
    config.resources.memory_mb = 128;
    config.resources.disk_headroom_mb = 64;
    save_config(&paths, &db, &config);
    let lease = JobLease::try_acquire(&db, JobStage::Corr, None, &[])?.unwrap();
    let owned = lease.database();
    let request = "a".repeat(64);
    owned.set_job_request(&request)?;
    let mut generation = Generation::begin(&owned, OutputGroup::Corr)?;
    let directory = &generation.head().payload_path;
    let edges = directory.join("edges_topk.h5");
    let manifest = directory.join("rnaa_corr_manifest.json");
    let tsv = format!("gene_a\tgene_b\tr\n{}", "G1\tG2\t0.5000\n".repeat(20_000));
    let mut file = FileBuilder::new();
    file.create_dataset("rnaa_edges_schema")
        .with_data::<u32>(&[1]);
    file.create_dataset("tsv_bytes")
        .with_data::<u8>(tsv.as_bytes())
        .with_maxshape(&[MaxExtent::unlimited()])
        .with_chunks(&[64 * 1024])
        .with_deflate(DeflateLevel::One);
    file.finish_to(fs::File::create(&edges)?)?;
    assert!(tsv.len() as u64 > fs::metadata(&edges)?.len() * 4 + 64 * 1024);
    fs::write(&manifest, "{}\n")?;
    let records = [
        artifact_record(db.project_id(), None, ArtifactKind::CorrEdges, &edges),
        artifact_record(db.project_id(), None, ArtifactKind::Manifest, &manifest),
    ];
    generation.seal(&[edges, manifest], &request)?;
    generation.commit(&records, |_| Ok(()))?;
    lease.finish_and_release(JobOutcome::Succeeded, None)?;

    let result = exported(root, &["export", "--what", "correlation"]);
    let decoded = rows(&result.join("corr/edges_topk.tsv"), b'\t');
    assert_eq!(decoded.len(), 20_001);
    assert_eq!(
        decoded[0],
        csv::ByteRecord::from(vec!["gene_a", "gene_b", "r"])
    );
    for row in &decoded[1..] {
        assert_eq!(
            row.deserialize::<(&str, &str, f64)>(None)?,
            ("G1", "G2", 0.5)
        );
    }
    Ok(())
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
            crate::support::tables::read_json(h5ad.join("export-manifest.json"));
        let execution = &manifest["execution_metrics"];
        assert!(execution["wall_ns"].as_u64().is_some_and(|ns| ns > 0));
        assert_eq!(
            execution["process_delta"]["phases"]["export.tables"]["calls"],
            1
        );
        assert!(
            execution["process_delta"]["counters"]["sha256_bytes"]
                .as_u64()
                .is_some_and(|bytes| bytes > 0)
        );
        let entry = manifest["files"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["output"].as_str().unwrap().ends_with(".h5ad"))
            .unwrap()
            .clone();
        let relative = entry["output"].as_str().unwrap();
        let source = hdf5_pure::File::open(entry["source"]["path"].as_str().unwrap()).unwrap();
        let filters = source.dataset("values").unwrap().filters().unwrap();
        if what == "counts" {
            assert_eq!(filters, [hdf5_pure::FilterId::Deflate]);
        } else {
            assert!(filters.is_empty());
        }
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
        assert_eq!(x.filters().unwrap(), [hdf5_pure::FilterId::Deflate]);
        assert_eq!(
            x.shape().unwrap(),
            [samples.len() as u64, genes.len() as u64]
        );
        let values: Vec<f64> = if what == "counts" {
            x.read::<u32>()
                .unwrap()
                .into_iter()
                .map(f64::from)
                .collect()
        } else {
            x.read::<f64>().unwrap()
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
        support::commands::fails_with_condition(
            root,
            &["export", "--what", what, "--format", "h5ad"],
            rnaa_storage::error::Condition::InvalidConfiguration,
        );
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
