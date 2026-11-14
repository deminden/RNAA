//! Shared actual native-count workflow setup; no DE parity oracle is inferred.
use super::commands::success;
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, LibraryLayout, ProjectConfig, ProjectPaths, RunRecord,
    RunState,
    util::{compute_sha256, file_size, now_rfc3339},
};
use std::{collections::BTreeMap, fs, io::Write, path::Path};

pub fn setup(root: &Path) -> (ProjectPaths, Database) {
    success(root, &["init"]);
    let paths = ProjectPaths::new(root);
    let db = Database::open(root).unwrap();
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(include_bytes!("../../../../fixtures/native_workflow_counts.tsv").as_slice());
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
