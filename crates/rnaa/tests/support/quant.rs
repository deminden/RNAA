//! Ready-reference raw-count fixture shared by index and preparation admission checks.
use super::commands::success;
use super::project::{TestProject, artifact_record, save_config};
use rnaa_storage::{Database, ProjectPaths, RunState, model::ArtifactKind};
use std::{fs, io::Write, path::Path};

pub const FOUR_RUNS: [&str; 4] = ["RUN1", "RUN2", "RUN3", "RUN4"];
pub const QUANT_TWO_CPUS: &[&str] = &["quant", "--worker-budget", "2", "--threads", "1"];

pub fn set_memory(paths: &ProjectPaths, db: &Database, memory_mb: u64) {
    super::project::configure_project(paths, db, |config| config.resources.memory_mb = memory_mb);
}

pub fn fixture_sequence(length: usize, state: &mut u64) -> String {
    (0..length)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            b"ACGT"[(*state & 3) as usize] as char
        })
        .collect()
}
pub fn setup(root: &Path, malformed_last: bool) -> (ProjectPaths, Database) {
    setup_runs(root, FOUR_RUNS.len(), malformed_last)
}

pub fn setup_runs(root: &Path, count: usize, malformed_last: bool) -> (ProjectPaths, Database) {
    setup_with_transcripts(root, count, malformed_last, 1)
}

pub fn setup_with_transcripts(
    root: &Path,
    count: usize,
    malformed_last: bool,
    transcripts: usize,
) -> (ProjectPaths, Database) {
    let (paths, db, mut config) = TestProject::new(root)
        .with_runs(count, "fixture", RunState::Verified, |run| {
            run.sample_accession = Some(format!("BIO_{}", run.run_accession));
        })
        .parts_with_config();
    let mut random = 59_u64;
    let sequence = (0..1200)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[((random >> 32) & 3) as usize] as char
        })
        .collect::<String>();
    let fasta = root.join("transcripts.fa");
    let annotation = root.join("transcripts.gtf");
    let mut cdna = fs::File::create(&fasta).unwrap();
    let mut gtf = fs::File::create(&annotation).unwrap();
    for i in 1..=transcripts {
        writeln!(cdna, ">tx{i}\n{sequence}").unwrap();
        writeln!(gtf, "chr1\tsynthetic\ttranscript\t1\t1200\t.\t+\t.\tgene_id \"G{i}\"; transcript_id \"tx{i}\";").unwrap();
    }
    drop((cdna, gtf));
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.disk_headroom_mb = 64;
    config.refs.custom_cdna = fasta.display().to_string();
    config.refs.custom_gtf = annotation.display().to_string();
    config.refs.index_k = 21;
    save_config(&paths, &db, &config);
    let read = format!("@read\n{}\n+\n{}\n", &sequence[30..130], "I".repeat(100));
    for index in 1..=count {
        let run = format!("RUN{index}");
        let raw = paths.raw_run_dir(&run).join("reads.fastq");
        fs::create_dir_all(raw.parent().unwrap()).unwrap();
        fs::write(
            &raw,
            if malformed_last && index == count {
                "@broken\nACGT\n+\nI\n"
            } else {
                &read
            },
        )
        .unwrap();
        record_raw(&db, &run, &raw);
    }
    // These tests constrain quant/preprocessing phases. Reference preparation has
    // its own admission tests and must finish before they hold the shared pool.
    success(root, &["refs", "prepare"]);
    (paths, db)
}
pub fn record_raw(db: &Database, run: &str, path: &Path) {
    db.record_artifact(&artifact_record(
        db.project_id(),
        Some(run),
        ArtifactKind::FastqSingle,
        path,
    ))
    .unwrap();
}
