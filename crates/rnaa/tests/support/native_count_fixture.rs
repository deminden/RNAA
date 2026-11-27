//! Shared actual native-count workflow setup; no DE parity oracle is inferred.
use super::native::WORKFLOW_COUNTS;
use super::project::{TestProject, register_count_samples, save_config};
use super::quant::{fixture_sequence, record_raw};
use super::tables::read_count_table;
use rnaa_storage::{Database, ProjectPaths, RunState};
use std::{fs, io::Write, path::Path};

pub fn setup(root: &Path) -> (ProjectPaths, Database) {
    let TestProject {
        paths,
        db,
        mut config,
    } = TestProject::new(root).with_design("~ condition");
    let (samples, mut counts) = read_count_table(WORKFLOW_COUNTS);
    counts.truncate(100);
    let mut state = 1729_u64;
    let sequences = counts
        .iter()
        .map(|_| fixture_sequence(1024, &mut state))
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
    config.refs.custom_cdna = cdna.display().to_string();
    config.refs.custom_gtf = annotation.display().to_string();
    config.quant.preprocess = false;
    config.quant.threads = 1;
    config.quant.worker_budget = 1;
    config.corr.threads = 1;
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 2048;
    config.resources.disk_headroom_mb = 0;
    config.resources.pool_root = root.join("pool").display().to_string();
    config.storage.shared_root = root.join("shared").display().to_string();
    save_config(&paths, &db, &config);
    register_count_samples(&paths, &db, &samples, RunState::Verified);
    for (column, sample) in samples.iter().enumerate() {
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
        record_raw(&db, sample, &path);
    }
    (paths, db)
}
