//! Paired-end counts depend on `quant.fragment_length_threads`, and on nothing else.
#![cfg(unix)]
use crate::joined_mates_integration::reverse_complement;
use crate::support::commands::{command, success};
use crate::support::project::{configure_project, write_reference_sources};
use crate::support::quant::fixture_sequence;
use crate::support::tables::read_json;
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectPaths, QuantArtifacts,
    util::{Sha256, file_checksum},
};
use std::{fmt::Write as _, fs, path::Path};

const GENES: usize = 12;
/// The mappers take 8 MB of bases at a time. The sample ends there, and three parts
/// are the fewest that show a difference.
const PAIRS: usize = 42_000;
const READ: usize = 300;
/// Counted by the released 0.12.0 from the same files with `--threads 2` and 4.
const RELEASED: [(usize, &str); 2] = [
    (2, include_str!("paired_threads/threads-2.tsv")),
    (4, include_str!("paired_threads/threads-4.tsv")),
];

/// A reference and the two files of one paired-end run.
fn write_inputs(root: &Path) -> (String, String) {
    let mut state = 4242;
    let transcripts: Vec<_> = (0..GENES)
        .map(|gene| fixture_sequence(1400 + 40 * gene, &mut state))
        .collect();
    let (mut fasta, mut gtf) = (String::new(), String::new());
    for (gene, sequence) in transcripts.iter().enumerate() {
        // The lengths of fragments come from genes with one transcript, and matter for
        // those with two.
        for (isoform, end) in [sequence.len(), sequence.len() - 200]
            .into_iter()
            .enumerate()
            .take(1 + gene % 2)
        {
            writeln!(fasta, ">tx{gene}{isoform}\n{}", &sequence[..end]).unwrap();
            writeln!(gtf, "chr1\tx\ttranscript\t1\t{end}\t.\t+\t.\tgene_id \"G{gene}\"; transcript_id \"tx{gene}{isoform}\";").unwrap();
        }
    }
    let mut random = |below: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % below as u64) as usize
    };
    let mut files = [String::new(), String::new()];
    for index in 0..PAIRS {
        let sequence = &transcripts[random(GENES).min(random(GENES))];
        // The later the pair, the longer: a larger sample has another distribution.
        let length = READ + 20 + random(120) + index * 200 / PAIRS;
        let end = sequence.len() - [0, 200][random(2)];
        let start = random(end - length + 1);
        let fragment = &sequence[start..start + length];
        let second = reverse_complement(&fragment[length - READ..]);
        for (file, read) in files.iter_mut().zip([&fragment[..READ], &second]) {
            writeln!(file, "@r{index}\n{read}\n+\n{}", "I".repeat(READ)).unwrap();
        }
    }
    for (name, text) in ["1", "2"].into_iter().zip(files) {
        fs::write(root.join(format!("reads_{name}.fastq")), text).unwrap();
    }
    (fasta, gtf)
}

fn add(root: &Path, run: &str) {
    let mates = ["1", "2"].map(|mate| root.join(format!("reads_{mate}.fastq")));
    let [first, second] = mates.each_ref().map(|path| path.to_str().unwrap());
    success(root, &["add", "--run", run, "--fastq", first, second]);
    success(root, &["resolve"]);
}

fn project() -> (tempfile::TempDir, ProjectPaths, Database) {
    let root = tempfile::tempdir().unwrap();
    success(root.path(), &["init"]);
    let (fasta, gtf) = write_inputs(root.path());
    let paths = ProjectPaths::new(root.path());
    let db = Database::open(root.path()).unwrap();
    configure_project(&paths, &db, |config| {
        write_reference_sources(root.path(), config, &fasta, &gtf);
        config.quant.preprocess = false;
        config.quant.bootstraps = 0;
        config.resources.pool_root = root.path().join("pool").display().to_string();
        config.resources.disk_headroom_mb = 0;
    });
    (root, paths, db)
}

fn set(paths: &ProjectPaths, db: &Database, threads: usize, mix: bool) {
    configure_project(paths, db, |config| {
        config.quant.fragment_length_threads = threads;
        config.quant.mix_fragment_length_threads = mix;
    });
}

/// Estimated counts by transcript.
fn counts(paths: &ProjectPaths, db: &Database, run: &str) -> Vec<(String, f64)> {
    let paths = paths.with_generation_heads(db).unwrap();
    let path = QuantArtifacts::for_run(&paths, run).abundance_h5;
    let (sha256, bytes) = (
        file_checksum::<Sha256>(&path).unwrap(),
        fs::metadata(&path).unwrap().len(),
    );
    let table = ManifestArtifact::from_sha256("abundance", &path, sha256, bytes);
    let mut text = Vec::new();
    rnaa_stages::abundance::export_hdf5(&table, &mut text, b'\t', &Fence::never()).unwrap();
    parse(&String::from_utf8(text).unwrap())
}

fn parse(table: &str) -> Vec<(String, f64)> {
    let rows = table.lines().skip(1).map(|line| {
        let fields: Vec<_> = line.split('\t').collect();
        (fields[0].to_owned(), fields[3].parse().unwrap())
    });
    rows.collect()
}

/// Processors differ in the last digits.
fn agree(left: &[(String, f64)], right: &[(String, f64)]) -> bool {
    left.len() == right.len()
        && left.iter().zip(right).all(|((left, a), (right, b))| {
            left == right && (a - b).abs() <= 1e-7 * a.abs().max(1.0)
        })
}

#[test]
fn paired_counts_are_those_of_earlier_releases_on_every_machine() {
    for options in [["--cpu-threads", "1"], ["--threads", "3"]] {
        let (root, paths, db) = project();
        add(root.path(), "RUN1");
        for (threads, released) in RELEASED {
            set(&paths, &db, threads, false);
            success(root.path(), &["quant", options[0], options[1]]);
            let counted = counts(&paths, &db, "RUN1");
            let selected = paths.with_generation_heads(&db).unwrap();
            let info = QuantArtifacts::for_run(&selected, "RUN1").run_info_json;
            let info: serde_json::Value = read_json(info);
            assert_eq!(info["rnaa_quant"]["fragment_length_threads"], threads);
            assert!(info["rnaa_quant"]["fragment_length_samples"].as_u64() > Some(1000));
            assert!(
                agree(&counted, &parse(released)),
                "{threads} {options:?} {counted:?}"
            );
        }
        // A project from before the setting follows the threads, as it always did.
        set(&paths, &db, 0, false);
        success(
            root.path(),
            &["quant", "--threads", "2", "--worker-budget", "2"],
        );
        assert!(agree(&counts(&paths, &db, "RUN1"), &parse(RELEASED[0].1)));
    }
    let [first, second] = RELEASED.map(|(_, table)| parse(table));
    assert!(!agree(&first, &second), "the fixture shows no difference");
}

#[test]
fn runs_sampled_in_another_way_are_not_mixed_by_accident() {
    let (root, paths, db) = project();
    add(root.path(), "RUN1");
    success(root.path(), &["quant"]);
    // Its reads are gone, so it keeps these counts.
    for mate in ["1", "2"] {
        let path = root.path().join(format!("reads_{mate}.fastq"));
        fs::rename(&path, path.with_extension("kept")).unwrap();
    }
    let gone = root.path().join("second");
    fs::create_dir(&gone).unwrap();
    write_inputs(&gone);
    let mates = ["1", "2"].map(|mate| gone.join(format!("reads_{mate}.fastq")));
    let [first, second] = mates.each_ref().map(|path| path.to_str().unwrap());
    success(
        root.path(),
        &["add", "--run", "RUN2", "--fastq", first, second],
    );
    success(root.path(), &["resolve"]);
    set(&paths, &db, 4, false);
    let output = command(root.path(), &["quant"]);
    let text = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{text}");
    assert!(
        text.contains("Set quant.fragment_length_threads = 2"),
        "{text}"
    );
    set(&paths, &db, 4, true);
    command(root.path(), &["quant"]);
    assert!(agree(&counts(&paths, &db, "RUN2"), &parse(RELEASED[1].1)));
}
