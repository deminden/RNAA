//! Results of each run under names that do not change.
#![cfg(unix)]
use crate::local_fastq_integration::{empty, mates, project, transcripts};
use crate::support::catalog::generation_head;
use crate::support::commands::{command, success};
use crate::support::tables::read_json;
use rnaa_storage::{QuantArtifacts, generations::OutputGroup};
use std::{fs, path::Path};

fn names(directory: &Path) -> Vec<String> {
    let mut names: Vec<_> = fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

#[test]
fn each_counted_run_gets_a_directory_with_its_tables_and_manifests() {
    let (root, paths, db) = project(empty);
    let reads = ["R1.fastq.gz", "R2.fastq.gz"].map(|name| root.path().join(name));
    for (path, bytes) in reads.iter().zip(mates(&transcripts())) {
        fs::write(path, bytes).unwrap();
    }
    let out = root.path().join("results");
    let export = ["export", "--per-run", out.to_str().unwrap()];
    assert!(!command(root.path(), &export).status.success());
    let [first, second] = reads.each_ref().map(|path| path.to_str().unwrap());
    success(
        root.path(),
        &[
            "add", "--fastq", first, second, "--run", "RUN1", "--sample", "S1",
        ],
    );
    success(root.path(), &["resolve"]);
    success(root.path(), &["quant", "--preprocess"]);
    success(root.path(), &export);

    let run = out.join("RUN1");
    assert_eq!(names(&out), ["RUN1"]);
    let files = [
        "abundance.h5",
        "fasterp.json",
        "gene_counts.tsv",
        "manifests",
        "rnaa_run.json",
        "run_info.json",
        "unique_counts.tsv",
    ];
    assert_eq!(names(&run), files);
    let manifests = ["preprocess.json", "quant.json", "reference.json"];
    assert_eq!(names(&run.join("manifests")), manifests);
    let selected = paths.with_generation_heads(&db).unwrap();
    let sealed = QuantArtifacts::for_run(&selected, "RUN1");
    for (exported, source) in [
        ("abundance.h5", &sealed.abundance_h5),
        ("unique_counts.tsv", &sealed.unique_counts),
    ] {
        assert_eq!(
            fs::read(run.join(exported)).unwrap(),
            fs::read(source).unwrap()
        );
    }
    for path in [&run, &run.join("manifests"), &run.join("abundance.h5")] {
        use std::os::unix::fs::PermissionsExt;
        let mode = fs::metadata(path).unwrap().permissions().mode();
        assert!(mode & 0o040 != 0, "{} is private", path.display());
    }
    let description: serde_json::Value = read_json(run.join("rnaa_run.json"));
    let head = generation_head(&db, OutputGroup::Quant, "RUN1");
    assert_eq!(description["quantification"], head.generation_id);
    assert_eq!(description["sample_accession"], "S1");
    assert_eq!(description["files"].as_array().unwrap().len(), 8);

    let table = fs::read_to_string(run.join("gene_counts.tsv")).unwrap();
    let rows: Vec<Vec<_>> = table
        .lines()
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows[0], ["gene_id", "gene_name", "est_counts", "tpm"]);
    assert_eq!(rows.len(), 7);
    let sum: f64 = rows[1..]
        .iter()
        .map(|row| row[2].parse::<f64>().unwrap())
        .sum();
    let info: serde_json::Value = read_json(run.join("run_info.json"));
    let mapped = info["n_pseudoaligned"].as_f64().unwrap();
    assert!((sum - mapped).abs() < 1e-6 * mapped, "{sum} {mapped}");

    // The same counts are left alone, new ones replace the directory, and
    // anything else in the way is not touched.
    let note = run.join("note.txt");
    fs::write(&note, "mine").unwrap();
    success(root.path(), &export);
    assert!(note.exists());
    success(
        root.path(),
        &["quant", "--preprocess", "--strand", "forward"],
    );
    success(root.path(), &export);
    assert!(!note.exists());
    assert_eq!(names(&out), ["RUN1"]);
    fs::remove_file(run.join("rnaa_run.json")).unwrap();
    assert!(!command(root.path(), &export).status.success());
    assert!(run.join("abundance.h5").exists());
}
