//! Adding, checking and removing what a project is made of.
use crate::support::{commands, project};
use commands::{command, root_command, success};
use rnaa_storage::{Database, RunState, model::InputType};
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

/// Three local runs, each its own sample.
fn three_runs(root: &Path) {
    success(root, &["init"]);
    for run in ["a", "b", "c"] {
        let reads = root.join(format!("{run}.fastq"));
        fs::write(&reads, format!("@{run}\nACGT\n+\nIIII\n")).unwrap();
        let reads = reads.to_str().unwrap();
        success(
            root,
            &["add", "--fastq", reads, "--run", run, "--sample", "SAMD1"],
        );
    }
    success(root, &["resolve"]);
}

fn listed(root: &Path, command_: &str) -> String {
    let output = command(root, &[command_]);
    assert!(output.status.success(), "{output:?}");
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn single_runs_are_left_out_and_taken_back_by_name() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    three_runs(root);
    success(root, &["add", "--exclude-run", "B"]);
    success(root, &["resolve"]);
    let runs = listed(root, "runs");
    assert!(runs.contains("\na\t") && !runs.contains("\nb\t"), "{runs}");
    assert!(listed(root, "remove").contains("--exclude-run\tB\t"));
    // The same again changes nothing and is no mistake.
    success(root, &["add", "--exclude-run", "b"]);
    success(root, &["remove", "--exclude-run", "b"]);
    refusal(root, &["remove", "--exclude-run", "b"]);
    success(root, &["resolve"]);
    assert!(listed(root, "runs").contains("\nb\t"));
}

#[test]
fn filters_that_match_nothing_are_refused_and_not_kept() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    three_runs(root);
    let before = listed(root, "remove");
    for (options, says) in [
        (["--exclude-run", "d"], "3 runs, but not this one"),
        (["--exclude-sample", "SAMD2"], "none of the 3 runs"),
        (["--include-sample", "SAMD2"], "none of the 3 runs"),
        (["--exclude-sample", "DRR176871"], "--exclude-run DRR176871"),
        (
            ["--exclude-where", "library_layout=OTHER"],
            "\"SINGLE\" (3)",
        ),
        (["--where", "library_layout=OTHER"], "\"SINGLE\" (3)"),
    ] {
        let told = refusal(root, &["add", options[0], options[1]]);
        assert!(told.contains(says) && told.contains("--force"), "{told}");
    }
    assert_eq!(listed(root, "remove"), before);
    success(root, &["add", "--force", "--exclude-sample", "SAMD2"]);
    let told = |arguments: &[&str]| {
        let output = command(root, arguments);
        String::from_utf8(output.stderr).unwrap()
    };
    // An explicit resolution always says it, with the way out.
    for _ in 0..2 {
        let told = told(&["resolve"]);
        assert!(
            told.contains("`rnaa remove --exclude-sample SAMD2`"),
            "{told}"
        );
    }
    // `run` resolves each time, and says only what is new.
    let run = told(&["run", "--until", "download"]);
    assert!(!run.contains("SAMD2"), "{run}");
    success(root, &["add", "--force", "--exclude-run", "d"]);
    let run = told(&["run", "--until", "download"]);
    assert!(
        !run.contains("SAMD2") && run.contains("--exclude-run d"),
        "{run}"
    );
}

#[test]
fn a_run_that_came_with_its_study_is_not_called_unknown() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    success(root, &["init"]);
    success(root, &["add", "DRP1"]);
    let db = Database::open(root).unwrap();
    let mut run = project::run_record(db.project_id(), "DRP1", "DRR1", RunState::Resolved);
    project::mock_run_metadata(&mut run);
    db.upsert_run(&run).unwrap();
    project::select_initial_cohort(&db, &[]);
    let told = refusal(root, &["remove", "drr1"]);
    assert!(told.contains("DRR1 is a run of this project"), "{told}");
    assert!(told.contains("`rnaa add --exclude-run DRR1`"), "{told}");
    let told = refusal(root, &["remove", "SAMP_DRR1"]);
    assert!(
        told.contains("`rnaa add --exclude-sample SAMP_DRR1`"),
        "{told}"
    );
    let told = refusal(root, &["remove", "DRR2"]);
    assert!(told.contains("this project has no DRR2"), "{told}");
    success(root, &["add", "--exclude-run", "DRR1"]);
    let told = refusal(root, &["remove", "DRR1"]);
    assert!(told.contains("`rnaa remove --exclude-run DRR1`"), "{told}");
}

#[test]
fn a_closed_pipe_ends_no_command() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    three_runs(root);
    for arguments in [&["runs"][..], &["runs", "--json"], &["resolve"]] {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        let status = std::process::Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(root)
            .args(arguments)
            .stdout(writer.try_clone().unwrap())
            .stderr(writer)
            .status()
            .unwrap();
        assert!(status.success(), "{arguments:?}: {status}");
    }
}
