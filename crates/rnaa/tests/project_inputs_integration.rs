//! Adding, checking and removing what a project is made of.
use crate::support::commands;
use commands::{command, root_command, success};
use rnaa_storage::{Database, model::InputType};
use std::{fs, path::Path};

fn refusal(root: &Path, args: &[&str]) -> String {
    let output = command(root, args);
    assert!(!output.status.success(), "{args:?}");
    String::from_utf8(output.stderr).unwrap()
}

fn inputs(root: &Path) -> Vec<(String, InputType)> {
    let inputs = Database::open(root).unwrap().list_inputs().unwrap();
    let mut inputs: Vec<_> = inputs
        .into_iter()
        .map(|input| (input.input_id, input.input_type))
        .collect();
    inputs.sort_by(|a, b| a.0.cmp(&b.0));
    inputs
}

#[test]
fn accessions_need_no_option_and_a_refused_command_adds_nothing() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    success(root, &["init"]);
    let table = root.join("bad.tsv");
    fs::write(&table, "run\tcondition\nSRR1\tA\n").unwrap();
    let table = table.to_str().unwrap();
    let text = refusal(root, &["add", "SRR1", "--metadata", table]);
    assert!(text.contains("rename it to run_accession"), "{text}");
    refusal(root, &["add", "SRR1", "--where", "condition"]);
    refusal(root, &["add", "SRR1", "GSE1"]);
    let text = refusal(root, &["add", table]);
    assert!(text.contains("--metadata"), "{text}");
    assert!(inputs(root).is_empty());

    success(root, &["add", "dra008311", "--id", "SRX2"]);
    assert_eq!(
        inputs(root),
        [
            ("DRA008311".into(), InputType::Submission),
            ("SRX2".into(), InputType::Experiment)
        ]
    );
}

#[test]
fn everything_that_was_added_can_be_removed() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    success(root, &["init"]);
    let table = root.join("conditions.tsv");
    fs::write(&table, "run_accession\tcondition\nSRR1\tA\n").unwrap();
    let table = table.to_str().unwrap();
    let add = ["add", "SRR1", "SRR2", "--where", "condition=A"];
    success(root, &add);
    success(
        root,
        &["add", "--exclude-sample", "SAMN1", "--metadata", table],
    );
    let db = Database::open(root).unwrap();
    let earlier = db.list_metadata_overrides().unwrap().remove(0);
    // The same file again is a new version of it.
    fs::write(table, "run_accession\tcondition\nSRR1\tB\n").unwrap();
    success(root, &["add", "--metadata", table]);
    let [current] = &db.list_metadata_overrides().unwrap()[..] else {
        panic!("one table");
    };
    assert_ne!(current.stored_path, earlier.stored_path);
    let copy = fs::read_to_string(&current.stored_path).unwrap();
    assert!(copy.contains("SRR1\tB"), "{copy}");
    // A file of the same name elsewhere is another table.
    fs::create_dir(root.join("other")).unwrap();
    let other = root.join("other/conditions.tsv");
    fs::copy(table, &other).unwrap();
    success(root, &["add", "--metadata", other.to_str().unwrap()]);
    let [first, second] = &db.list_metadata_overrides().unwrap()[..] else {
        panic!("two tables");
    };

    // A lost copy is named with the command that forgets it.
    fs::remove_file(&first.stored_path).unwrap();
    let text = refusal(root, &["resolve"]);
    assert!(
        text.contains(&format!("rnaa remove --metadata {}", first.id)),
        "{text}"
    );
    let listed = command(root, &["remove"]);
    let listed = String::from_utf8(listed.stdout).unwrap();
    assert_eq!(listed.lines().count(), 7, "{listed}");
    assert_eq!(listed.matches("copy is gone").count(), 1, "{listed}");

    // Nothing is removed if one name is unknown or not unique.
    refusal(root, &["remove", "SRR1", "SRR9"]);
    let text = refusal(root, &["remove", "SRR1", "--metadata", "conditions.tsv"]);
    assert!(text.contains("by its number"), "{text}");
    assert_eq!(inputs(root).len(), 4);

    success(root, &["remove", "--metadata", &first.id.to_string()]);
    assert_eq!(db.list_metadata_overrides().unwrap()[0].id, second.id);
    let remove = ["remove", "srr1", "--where", "condition=a"];
    success(
        root,
        &[&remove[..], &["--metadata", "conditions.tsv"]].concat(),
    );
    success(root, &["remove", "--exclude-sample", "SAMN1"]);
    assert_eq!(inputs(root), [("SRR2".into(), InputType::Run)]);
    assert!(db.list_metadata_overrides().unwrap().is_empty());
}

#[test]
fn no_value_of_the_metrics_variable_stops_a_command() {
    let root = tempfile::tempdir().unwrap();
    success(root.path(), &["init"]);
    for (value, measured) in [
        ("1", true),
        ("yes", true),
        ("true", true),
        ("0", false),
        ("", false),
    ] {
        let mut command = root_command(root.path());
        let output = command
            .env("RNAA_METRICS", value)
            .arg("remove")
            .output()
            .unwrap();
        assert!(output.status.success(), "{value:?}");
        let text = String::from_utf8(output.stderr).unwrap();
        assert_eq!(text.contains("metrics\t"), measured, "{value:?}: {text}");
    }
}

#[test]
fn an_edited_table_changes_the_runs_and_the_open_ones_are_listed() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    success(root, &["init"]);
    for run in ["a", "b", "c"] {
        let reads = root.join(format!("{run}.fastq"));
        fs::write(&reads, format!("@{run}\nACGT\n+\nIIII\n")).unwrap();
        success(
            root,
            &["add", "--fastq", reads.to_str().unwrap(), "--run", run],
        );
    }
    let table = root.join("keep.tsv");
    let write = |keep: [&str; 3]| {
        let [a, b, c] = keep;
        let text = format!("run_accession\tkeep\na\t{a}\nb\t{b}\nc\t{c}\n");
        fs::write(&table, text).unwrap();
    };
    let listed = |options: &[&str]| -> Vec<String> {
        let output = command(root, &[&["runs", "--json"], options].concat());
        assert!(output.status.success(), "{output:?}");
        let rows: Vec<serde_json::Value> = serde_json::from_slice(&output.stdout).unwrap();
        let mut runs: Vec<_> = rows
            .iter()
            .map(|row| row["run_accession"].as_str().unwrap().to_owned())
            .collect();
        runs.sort();
        runs
    };
    write(["yes", "yes", "no"]);
    let path = table.to_str().unwrap();
    success(root, &["add", "--metadata", path, "--where", "keep=yes"]);
    success(root, &["resolve"]);
    assert_eq!(listed(&[]), ["a", "b"]);
    assert_eq!(listed(&["--state", "verified,quant_failed"]), ["a", "b"]);
    assert!(listed(&["--state", "DOWNLOADING"]).is_empty());
    refusal(root, &["runs", "--state", "LOST"]);

    write(["yes", "no", "no"]);
    let output = command(root, &["resolve"]);
    let told = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{told}");
    assert!(told.contains("was edited"), "{told}");
    assert!(told.contains("left: 1 (b)"), "{told}");
    assert_eq!(listed(&["--all"]), ["a"]);

    // A table that cannot be read changes nothing.
    fs::write(&table, "run\tkeep\na\tno\n").unwrap();
    let output = command(root, &["resolve"]);
    let told = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{told}");
    assert!(told.contains("the earlier version stays"), "{told}");
    assert_eq!(listed(&[]), ["a"]);
    let status = command(root, &["status"]);
    let status = String::from_utf8(status.stdout).unwrap();
    assert!(
        status.contains("unfinished\ta\tVERIFIED for 0 min"),
        "{status}"
    );
}
