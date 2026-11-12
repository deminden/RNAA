//! Real native counts through analysis, reuse and on-demand transcript export.
#[path = "support/commands.rs"]
mod commands;
use commands::{command, success};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, LibraryLayout, ProjectConfig, ProjectPaths, RunRecord,
    RunState,
    generations::OutputGroup,
    util::{compute_sha256, file_size, now_rfc3339},
};
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::{Path, PathBuf},
};

fn setup(root: &Path) -> (ProjectPaths, Database) {
    success(root, &["init"]);
    let paths = ProjectPaths::new(root);
    let db = Database::open(root).unwrap();
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(include_bytes!("../../../fixtures/native_workflow_counts.tsv").as_slice());
    let samples = table
        .headers()
        .unwrap()
        .iter()
        .skip(1)
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let counts = table
        .records()
        .take(100)
        .map(|row| row.unwrap())
        .collect::<Vec<_>>();
    let mut state = 1729_u64;
    let sequences = counts
        .iter()
        .map(|_| {
            (0..1024)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    b"ACGT"[(state & 3) as usize] as char
                })
                .collect::<String>()
        })
        .collect::<Vec<_>>();
    let mut fasta = String::new();
    let mut gtf = String::new();
    for (i, row) in counts.iter().enumerate() {
        let gene = &row[0];
        let sequence = &sequences[i];
        fasta.push_str(&format!(">t{gene}\n{sequence}\n"));
        gtf.push_str(&format!("chr1\tsynthetic\ttranscript\t1\t1024\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"t{gene}\"; gene_name \"Symbol{gene}\"; gene_type \"protein_coding\";\n"));
    }
    let cdna = root.join("synthetic.fa");
    let annotation = root.join("synthetic.gtf");
    fs::write(&cdna, fasta).unwrap();
    fs::write(&annotation, gtf).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.refs.custom_cdna = cdna.display().to_string();
    config.refs.custom_gtf = annotation.display().to_string();
    config.quant.preprocess = false;
    config.quant.threads = 1;
    config.quant.worker_budget = 1;
    config.deseq2.design = "~ condition".into();
    config.corr.model = "~ condition".into();
    config.corr.threads = 1;
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 2048;
    config.resources.disk_headroom_mb = 0;
    config.resources.pool_root = root.join("pool").display().to_string();
    config.storage.shared_root = root.join("shared").display().to_string();
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
    let mut sheet = String::from("run_accession\tcondition\n");
    for (column, sample) in samples.iter().enumerate() {
        let condition = if column < 4 { "A" } else { "B" };
        sheet.push_str(&format!("{sample}\t{condition}\n"));
        db.upsert_run(&RunRecord {
            project_id: db.project_id().into(),
            study_accession: "synthetic".into(),
            source_study_accession: None,
            run_accession: sample.clone(),
            sample_accession: Some(format!("BIO{column}")),
            experiment_accession: None,
            library_layout: LibraryLayout::Single,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: BTreeMap::from([("condition".into(), condition.into())]),
            state: RunState::Verified,
            last_error: None,
            updated_at: now_rfc3339(),
        })
        .unwrap();
        let dir = paths.raw_run_dir(sample);
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("{sample}.fastq"));
        let mut output = std::io::BufWriter::new(fs::File::create(&path).unwrap());
        for (i, row) in counts.iter().enumerate() {
            for read in 0..row[column + 1].parse::<usize>().unwrap() {
                let start = 50 + read % 700;
                writeln!(
                    output,
                    "@{i}_{read}\n{}\n+\n{}",
                    &sequences[i][start..start + 100],
                    "I".repeat(100)
                )
                .unwrap();
            }
        }
        output.flush().unwrap();
        drop(output);
        db.record_artifact(&ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some(sample.clone()),
            kind: ArtifactKind::FastqSingle,
            path: path.display().to_string(),
            blob_id: None,
            shared_path: None,
            checksum_type: "sha256".into(),
            checksum: compute_sha256(&path).unwrap(),
            bytes: file_size(&path).unwrap(),
            created_at: now_rfc3339(),
        })
        .unwrap();
    }
    fs::write(paths.samplesheet_path(), sheet).unwrap();
    (paths, db)
}

fn export(root: &Path, selection: &str, format: &str) -> PathBuf {
    let output = command(root, &["export", "--what", selection, "--format", format]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    PathBuf::from(
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .find_map(|line| line.strip_prefix("export\t"))
            .unwrap(),
    )
}

#[test]
fn native_hdf5_only_counts_support_de_correlation_strict_exports_and_reuse() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    let heads = db.generation_heads().unwrap();
    let quant = heads
        .iter()
        .filter(|head| head.output_group == OutputGroup::Quant)
        .collect::<Vec<_>>();
    assert_eq!(quant.len(), 8);
    assert!(
        db.quant_metadata_plan().unwrap().memory_bytes
            > db.analysis_metadata_plan().unwrap().memory_bytes
    );
    for head in &quant {
        let dir = head
            .paths(&paths)
            .unwrap()
            .quant_run_dir(&head.subject, "kallistors");
        assert!(dir.join("abundance.h5").is_file());
        assert!(!dir.join("abundance.tsv").exists());
        assert_eq!(db.generation_output_artifacts(head).unwrap().len(), 3);
    }
    let tsv = export(root.path(), "transcripts", "tsv");
    let csv = export(root.path(), "transcripts", "csv");
    for head in &quant {
        let relative = PathBuf::from("quant").join(&head.generation_id);
        let read = |path: PathBuf, delimiter| {
            csv::ReaderBuilder::new()
                .delimiter(delimiter)
                .from_path(path)
                .unwrap()
                .records()
                .map(|row| row.unwrap())
                .collect::<Vec<_>>()
        };
        let a = read(tsv.join(&relative).join("abundance.tsv"), b'\t');
        let b = read(csv.join(&relative).join("abundance.csv"), b',');
        assert_eq!(a, b);
        assert_eq!(a.len(), 100);
    }
    success(root.path(), &["normalize"]);
    success(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    success(root.path(), &["corr"]);
    success(root.path(), &["export", "--require-current"]);
    success(root.path(), &["survey", "--require-current"]);
    let de = db
        .generation_head(OutputGroup::De, db.project_id())
        .unwrap()
        .unwrap();
    let directory = de.paths(&paths).unwrap().de_project_dir(db.project_id());
    let tables = db
        .generation_output_artifacts(&de)
        .unwrap()
        .into_iter()
        .filter(|file| matches!(file.kind.as_str(), "DE_TABLE" | "SIZE_FACTORS"))
        .collect::<Vec<_>>();
    assert_eq!(
        tables.len(),
        2,
        "one canonical result table plus size factors"
    );
    assert!(tables.iter().all(rnaa_stages::analysis_tables::is_hdf5));
    assert!(!directory.join("de_condition_B_vs_A.tsv").exists());
    assert!(!directory.join("de_condition_B_vs_A_annotated.tsv").exists());
    assert!(!directory.join("size_factors.tsv").exists());
    for format in ["tsv", "csv"] {
        let exported = export(root.path(), "all", format);
        let delimiter = if format == "tsv" { b'\t' } else { b',' };
        for source in &tables {
            for annotated in [false, true] {
                if annotated && source.kind == "SIZE_FACTORS" {
                    continue;
                }
                let stem = Path::new(&source.path)
                    .file_stem()
                    .unwrap()
                    .to_str()
                    .unwrap();
                let suffix = if annotated { "_annotated" } else { "" };
                let file = exported.join("de").join(format!("{stem}{suffix}.{format}"));
                let mut expected = Vec::new();
                rnaa_stages::analysis_tables::export_hdf5(
                    source,
                    &mut expected,
                    delimiter,
                    annotated,
                    &|| Ok(()),
                )
                .unwrap();
                assert_eq!(fs::read(file).unwrap(), expected);
                assert!(source.matches_file().unwrap());
            }
        }
        let mut annotated = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .from_path(
                exported
                    .join("de")
                    .join(format!("de_condition_B_vs_A_annotated.{format}")),
            )
            .unwrap();
        let rows = annotated
            .records()
            .map(|row| row.unwrap())
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 100);
        assert!(
            rows.iter()
                .all(|row| row[1] == format!("Symbol{}", &row[0]))
        );
    }
    let finished = db.generation_heads().unwrap();
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    success(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    success(root.path(), &["corr"]);
    assert_eq!(db.generation_heads().unwrap(), finished);
    for head in quant {
        assert!(db.verify_generation_head(head).unwrap());
        assert!(
            !head
                .paths(&paths)
                .unwrap()
                .quant_run_dir(&head.subject, "kallistors")
                .join("abundance.tsv")
                .exists()
        );
    }
}
