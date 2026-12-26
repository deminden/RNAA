//! Runs from FASTQ files that are already on disk.
#![cfg(unix)]
use crate::support::catalog::run_state;
use crate::support::cli_fixture::write_gzip;
use crate::support::commands::{command, json_output, success};
use crate::support::download::{self, Server};
use crate::support::project::{configure_project, temporary_project, write_reference_sources};
use crate::support::quant::fixture_sequence;
use rnaa_storage::{
    Database, ProjectPaths, QuantArtifacts, RemoteFileKind, RunState,
    util::{Sha256, file_checksum},
};
use std::{fs, path::Path};

const SEQUENCES: usize = 6;

pub(crate) fn transcripts() -> Vec<String> {
    let mut random = 77;
    (0..SEQUENCES)
        .map(|_| fixture_sequence(900, &mut random))
        .collect()
}

/// Two gzip files with 300 pairs.
pub(crate) fn mates(transcripts: &[String]) -> [Vec<u8>; 2] {
    let reverse = |sequence: &str| -> String {
        let complement = |base| match base {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        };
        sequence.chars().rev().map(complement).collect()
    };
    let mut files = [String::new(), String::new()];
    for pair in 0..300 {
        let start = pair * 31 % 600;
        let fragment = &transcripts[pair * pair % SEQUENCES][start..start + 240 + pair % 20];
        let second = reverse(&fragment[fragment.len() - 75..]);
        for (file, read) in files.iter_mut().zip([&fragment[..75], &second]) {
            file.push_str(&format!("@read{pair}\n{read}\n+\n{}\n", "I".repeat(75)));
        }
    }
    files.map(|file| {
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("reads.gz");
        write_gzip(&path, file);
        fs::read(path).unwrap()
    })
}

pub(crate) fn project(
    setup: impl FnOnce(&Path) -> (ProjectPaths, Database),
) -> (tempfile::TempDir, ProjectPaths, Database) {
    let (root, paths, db) = temporary_project(setup);
    let fasta = transcripts()
        .iter()
        .enumerate()
        .map(|(gene, sequence)| format!(">tx{gene}.1\n{sequence}\n"))
        .collect::<String>();
    let gtf = (0..SEQUENCES)
        .map(|gene| format!("chr1\tx\ttranscript\t1\t900\t.\t+\t.\tgene_id \"G{gene}.1\"; transcript_id \"tx{gene}.1\";\n"))
        .collect::<String>();
    configure_project(&paths, &db, |config| {
        write_reference_sources(root.path(), config, &fasta, &gtf);
        config.quant.unique_counts = true;
        config.quant.worker_budget = 1;
        config.resources.memory_mb = 1024;
        config.resources.disk_headroom_mb = 0;
    });
    (root, paths, db)
}

pub(crate) fn empty(root: &Path) -> (ProjectPaths, Database) {
    success(root, &["init"]);
    (ProjectPaths::new(root), Database::open(root).unwrap())
}

pub(crate) fn results(paths: &ProjectPaths, db: &Database, run: &str) -> [String; 2] {
    let paths = paths.with_generation_heads(db).unwrap();
    let files = QuantArtifacts::for_run(&paths, run);
    [&files.abundance_h5, &files.unique_counts].map(|path| file_checksum::<Sha256>(path).unwrap())
}

const QUANT: &[&str] = &["quant", "--preprocess", "--fastq-retention", "none"];

#[test]
fn local_files_give_the_counts_of_the_same_files_downloaded() {
    let reads = mates(&transcripts());
    let (remote, paths, db) = project(download::setup);
    let server = Server::new();
    let files = [RemoteFileKind::FastqR1, RemoteFileKind::FastqR2]
        .into_iter()
        .zip(&reads)
        .enumerate()
        .map(|(index, (kind, body))| {
            let name = format!("RUN1_{}.fastq.gz", index + 1);
            server.origin(&format!("/{name}"), body.clone(), Some("\"v1\""), 200);
            let mut file = server.remote(remote.path(), &format!("/{name}"), &name, true);
            file.kind = kind;
            file
        })
        .collect();
    download::choose(&db, files);
    let mut run = db.list_runs().unwrap().remove(0);
    run.library_layout = rnaa_storage::LibraryLayout::Paired;
    db.upsert_run(&run).unwrap();
    success(remote.path(), &["download"]);
    success(remote.path(), QUANT);
    let expected = results(&paths, &db, "RUN1");

    let outside = tempfile::tempdir().unwrap();
    let names = ["forward.fq.gz", "backward.fq.gz"].map(|name| outside.path().join(name));
    for (path, body) in names.iter().zip(&reads) {
        fs::write(path, body).unwrap();
    }
    let [first, second] = names.each_ref().map(|path| path.to_str().unwrap());
    for copy in [false, true] {
        let (root, paths, db) = project(empty);
        let mut add = vec![
            "add", "--fastq", first, second, "--run", "RUN1", "--sample", "liver 1",
        ];
        if copy {
            add.push("--copy");
        }
        success(root.path(), &add);
        success(root.path(), &["resolve"]);
        success(root.path(), QUANT);
        assert_eq!(results(&paths, &db, "RUN1"), expected, "copy {copy}");
        // Retention removes the project's own files only.
        assert!(names.iter().all(|path| path.exists()));
        let own = paths.raw_dir.join("local/RUN1/forward.fq.gz");
        assert!(!own.exists());
        let lineage = json_output(root.path(), &["lineage", "--group", "quant", "--verify"]);
        let text = lineage.to_string();
        let digest = file_checksum::<Sha256>(&names[0]).unwrap();
        let path = if copy {
            own
        } else {
            fs::canonicalize(&names[0]).unwrap()
        };
        assert!(text.contains(&digest) && text.contains(path.to_str().unwrap()));
        let sheet = fs::read_to_string(paths.samplesheet_path()).unwrap();
        assert!(sheet.contains("liver 1"), "{sheet}");
        // Finished counts are kept, also after another resolve.
        success(root.path(), &["resolve"]);
        success(root.path(), QUANT);
        assert_eq!(results(&paths, &db, "RUN1"), expected);
    }
}

#[test]
fn a_table_adds_single_and_paired_runs_with_metadata() {
    let reads = mates(&transcripts());
    let outside = tempfile::tempdir().unwrap();
    for (name, body) in [("a_1.fq.gz", 0), ("a_2.fq.gz", 1), ("b.fq.gz", 0)] {
        fs::write(outside.path().join(name), &reads[body]).unwrap();
    }
    let table = outside.path().join("runs.csv");
    fs::write(
        &table,
        "run,sample,fastq_1,fastq_2,condition\nA,liver,a_1.fq.gz,a_2.fq.gz,treated\nB,,b.fq.gz,,control\n",
    )
    .unwrap();
    let (root, paths, db) = project(empty);
    success(
        root.path(),
        &["add", "--fastq-table", table.to_str().unwrap()],
    );
    success(root.path(), &["resolve"]);
    success(root.path(), &["quant"]);
    for run in ["A", "B"] {
        assert_eq!(run_state(&db, run), RunState::QuantDone);
    }
    let sheet = fs::read_to_string(paths.samplesheet_path()).unwrap();
    assert!(sheet.contains("treated") && sheet.contains("control"));

    // Edited files are refused until the run is added again.
    let path = outside.path().join("b.fq.gz");
    fs::write(&path, &reads[1]).unwrap();
    let quant = command(root.path(), &["quant", "--strand", "forward"]);
    assert_eq!(quant.status.code(), Some(3));
    let stderr = String::from_utf8_lossy(&quant.stderr);
    assert!(stderr.contains("changed after it was added"), "{stderr}");
    let before = results(&paths, &db, "B");
    success(
        root.path(),
        &["add", "--fastq", path.to_str().unwrap(), "--run", "B"],
    );
    success(root.path(), &["resolve"]);
    success(root.path(), &["quant"]);
    assert_ne!(results(&paths, &db, "B"), before);
}

#[test]
fn wrong_local_runs_are_refused_before_they_are_stored() {
    let (root, _, db) = project(empty);
    let file = root.path().join("reads.fq");
    fs::write(&file, "@r\nACGT\n+\nIIII\n").unwrap();
    let file = file.to_str().unwrap();
    for (args, message) in [
        (vec!["--fastq", file, "--run", "a/b"], "run name"),
        (vec!["--fastq", file, file, "--run", "A"], "duplicate FASTQ"),
        (vec!["--fastq", "/no/such.fq", "--run", "A"], "cannot open"),
        (vec!["--fastq", file], "--run"),
        (vec!["--copy"], "--copy needs"),
    ] {
        let output = command(root.path(), &[&["add"][..], &args].concat());
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(message),
            "{stderr}"
        );
    }
    assert!(db.list_inputs().unwrap().is_empty());
    success(root.path(), &["add", "--fastq", file, "--run", "A"]);
    let output = command(root.path(), &["add", "--fastq", file, "--run", "B"]);
    assert!(String::from_utf8_lossy(&output.stderr).contains("belongs to both"));
}
