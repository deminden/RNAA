//! Isoform tests of groups that are large enough for the outlier replacement of DESeq2.
use crate::support::{
    commands::{checked_output, command, json_output, success},
    project::{TestProject, configure_project, write_reference_sources},
    quant::{fixture_sequence, record_raw},
    tables::read_json,
};
use rnaa_storage::{Database, ProjectPaths, RunState};
use serde_json::Value;
use std::{fmt::Write as _, fs, path::Path};

const REFERENCE: usize = 7;
const TEST: usize = 8;
const ANALYSIS: [&str; 5] = ["deseq2", "--contrast", "condition", "B", "A"];

/// Reads of one end, with many more of transcript 3 in the run that is an outlier.
fn reads(transcripts: &[String], run: usize, outlier: bool) -> String {
    let mut text = String::new();
    let mut state = run as u64 + 1;
    let extra = if outlier { 2500 } else { 0 };
    for index in 0..4000 + extra {
        let mut random = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % transcripts.len()
        };
        let chosen = random().min(random());
        let transcript = &transcripts[if index < 4000 { chosen } else { 3 }];
        let start = (index * 37) % (transcript.len() - 90);
        let read = &transcript[start..start + 90];
        writeln!(text, "@r{index}\n{read}\n+\n{}", "I".repeat(90)).unwrap();
    }
    text
}

/// Seven and eight biological samples, the first of them with two runs.
fn counted(root: &Path) {
    let runs = REFERENCE + TEST + 1;
    let sample = |run: &str| -> usize {
        let number: usize = run.trim_start_matches("RUN").parse().unwrap();
        if number == runs { 1 } else { number }
    };
    let (paths, db) = TestProject::new(root)
        .with_runs(runs, "replicates", RunState::Verified, |run| {
            let sample = sample(&run.run_accession);
            run.sample_accession = Some(format!("BIO_{sample}"));
            let condition = if sample <= REFERENCE { "A" } else { "B" };
            run.metadata = [("condition".into(), condition.into())].into();
        })
        .parts();
    let mut state = 71;
    let transcripts: Vec<_> = (0..120)
        .map(|_| fixture_sequence(600, &mut state))
        .collect();
    configure_project(&paths, &db, |config| {
        let (mut fasta, mut gtf) = (String::new(), String::new());
        for (index, sequence) in transcripts.iter().enumerate() {
            writeln!(fasta, ">tx{index}\n{sequence}").unwrap();
            writeln!(gtf, "chr1\tx\ttranscript\t1\t600\t.\t+\t.\tgene_id \"G{}\"; transcript_id \"tx{index}\";", index / 2).unwrap();
        }
        write_reference_sources(root, config, &fasta, &gtf);
        config.resources.pool_root = root.join("pool").display().to_string();
        config.resources.disk_headroom_mb = 64;
        config.quant.preprocess = false;
        config.deseq2.design = "~ condition".into();
    });
    for run in 1..=runs {
        let name = format!("RUN{run}");
        let raw = paths.raw_run_dir(&name).join("reads.fastq");
        fs::create_dir_all(raw.parent().unwrap()).unwrap();
        fs::write(&raw, reads(&transcripts, run, run == REFERENCE + 3)).unwrap();
        record_raw(&db, &name, &raw);
    }
    let mut sheet = String::from("run_accession\tsample_accession\tcondition\n");
    for run in db.list_runs().unwrap() {
        let sample = run.sample_accession.unwrap();
        let condition = &run.metadata["condition"];
        writeln!(sheet, "{}\t{sample}\t{condition}", run.run_accession).unwrap();
    }
    fs::write(paths.samplesheet_path(), sheet).unwrap();
    success(root, &["refs", "prepare"]);
    success(root, &["quant"]);
}

/// The parameters in the manifest of the published result, and one of its files.
fn result(root: &Path, file: &str) -> (Value, Option<Vec<u8>>) {
    let paths = ProjectPaths::new(root);
    let db = Database::open(root).unwrap();
    let directory = paths
        .with_generation_heads(&db)
        .unwrap()
        .de_project_dir(db.project_id());
    let manifest: Value = read_json(directory.join("deseq2_manifest.json"));
    (
        manifest["parameters"].clone(),
        fs::read(directory.join(file)).ok(),
    )
}

#[test]
fn isoforms_are_tested_in_groups_of_seven_and_more() {
    const TABLE: &str = "isoforms_condition_B_vs_A.h5";
    const COUNTS: &str = "isoform_counts.h5";
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    counted(root);

    // A contrast that cannot be tested is refused before the long work.
    let output = command(root, &["deseq2", "--contrast", "condition", "C", "A"]);
    let text = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        !output.status.success() && !text.contains("drawing"),
        "{text}"
    );

    success(root, &ANALYSIS);
    let (replaced, table) = result(root, TABLE);
    let refitted = replaced["isoforms"]["outlier_refitted"].as_u64().unwrap();
    assert!(refitted > 0, "{replaced}");
    assert!(replaced["outlier_refitted_genes"].as_u64().unwrap() > 0);
    let counts = result(root, COUNTS).1.unwrap();

    draws_of_an_export_are_used(root, &table);
    limits_are_asked_of_samples(root);

    // The second correction adds columns and changes no fit.
    success(root, &[&ANALYSIS[..], &["--stagewise"]].concat());
    let (stagewise, other) = result(root, TABLE);
    assert_eq!(stagewise["isoforms"]["outlier_refitted"], refitted);
    assert_ne!(other, table);

    success(
        root,
        &[&ANALYSIS[..], &["--no-outlier-replacement"]].concat(),
    );
    let (kept, other) = result(root, TABLE);
    assert_eq!(kept["isoforms"]["outlier_refitted"], 0);
    assert_eq!(kept["outlier_refitted_genes"], 0);
    assert_eq!(kept["outlier_policy"], "cooks_cutoff");
    assert_ne!(other, table);
    // The table of counts holds what was counted in both cases.
    assert!(result(root, COUNTS).1.unwrap() == counts);
}

/// The export of joint draws leaves behind what the tests need, to the last digit.
fn draws_of_an_export_are_used(root: &Path, table: &Option<Vec<u8>>) {
    let [draws, cache] = ["draws", "cache"].map(|name| root.join(name));
    let [draws, cache] = [&draws, &cache].map(|path| path.to_str().unwrap());
    let export = [
        "export",
        "--draws",
        draws,
        "--bootstraps",
        "20",
        "--bootstrap-cache",
        cache,
    ];
    // A sample without one of its runs is refused, and the others are written.
    let db = Database::open(root).unwrap();
    db.set_run_state("RUN16", RunState::Resolved, None).unwrap();
    let output = command(root, &export);
    let text = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        !output.status.success() && text.contains("BIO_1 (RUN16)"),
        "{text}"
    );
    db.set_run_state("RUN16", RunState::QuantDone, None)
        .unwrap();
    let output = String::from_utf8(checked_output(root, &export).stdout).unwrap();
    assert!(
        output.contains("samples\t15\nalready_there\t14"),
        "{output}"
    );

    fs::remove_dir_all(root.join("bootstraps")).unwrap();
    let output = command(
        root,
        &[&ANALYSIS[..], &["--bootstrap-cache", cache]].concat(),
    );
    let text = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success() && text.contains("16 taken\t0 new"),
        "{text}"
    );
    let (parameters, again) = result(root, "isoforms_condition_B_vs_A.h5");
    assert_eq!(parameters["isoforms"]["bootstraps"]["RUN16"]["samples"], 16);
    assert!(again == *table);
}

/// Each run has 4,000 reads. Two of them are one sample, and the outlier has more.
fn limits_are_asked_of_samples(root: &Path) {
    let db = Database::open(root).unwrap();
    let paths = ProjectPaths::new(root);
    let failed = |each_run: bool| {
        configure_project(&paths, &db, |config| {
            config.qc.min_mapped_fragments = 4500;
            config.qc.each_run = each_run;
        });
        let report = json_output(root, &["qc", "samples", "--json"]);
        let first = report["entries"][0]["reasons"][0].as_str().unwrap();
        assert!(
            first.ends_with("mapped fragments are fewer than 4500"),
            "{first}"
        );
        report["failed"].as_u64().unwrap()
    };
    assert_eq!(failed(true), 15);
    assert_eq!(failed(false), 13);
    let output = command(root, &ANALYSIS);
    let text = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        text.contains("13 of 16 counted runs are not used"),
        "{text}"
    );
    configure_project(&paths, &db, |config| config.qc = Default::default());
}
