//! Several workers count the runs of one queue, each once, as one project would.
#![cfg(unix)]
use crate::support::{
    commands::{checked_output, command, json_output, success},
    download::Server,
    project::{TestProject, configure_project, run_record, write_reference_sources},
    quant::fixture_sequence,
    tables::read_json,
    worker::Worker,
};
use rnaa_runtime::test_wait::until;
use rnaa_storage::{LibraryLayout, RemoteFileKind, RunRecord, RunState};
use serde_json::Value;
use std::{
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
    time::{Duration, SystemTime},
};

#[path = "queue_integration/draws.rs"]
mod draws;
#[path = "queue_integration/ended.rs"]
mod ended;
#[path = "queue_integration/excluded.rs"]
mod excluded;
#[path = "queue_integration/fixture.rs"]
mod fixture;
#[path = "queue_integration/live.rs"]
mod live;
#[path = "queue_integration/stalled.rs"]
mod stalled;
use ended::counting;
use fixture::*;

/// Reads that a worker holds on its disk, without those of `run`.
fn local_reads(fixture: &Fixture, run: &str) -> Vec<PathBuf> {
    let mut found = Vec::new();
    let mut open = vec![fixture.root.path().join("local")];
    while let Some(directory) = open.pop() {
        // Files come and go meanwhile.
        for entry in fs::read_dir(directory).into_iter().flatten().flatten() {
            let path = entry.path();
            let text = path.to_string_lossy().into_owned();
            if path.is_dir() {
                open.push(path);
            } else if text.contains(".fastq") && !text.contains(run) {
                found.push(path);
            }
        }
    }
    found
}

#[test]
fn reads_of_finished_runs_are_deleted_while_the_command_goes_on() {
    let fixture = Fixture::with_runs(20);
    let last = run_name(19);
    // Its download goes on all the time, and so does the command.
    fixture.server.hold(&origin(&last), 1000);
    let order = fixture.root.path().join("order.tsv");
    fs::write(&order, format!("run\tpriority\n{last}\t1\n")).unwrap();
    let order = order.to_str().unwrap();
    success(
        fixture.root.path(),
        &["queue", "prioritize", fixture.queue(), order],
    );
    let worker = Worker(fixture.work(&[]).spawn().unwrap());
    until(Duration::from_secs(60), "a counting command", || {
        counting(&worker).is_some()
    });
    let command = counting(&worker);
    let (mut largest, mut left) = (0, Vec::new());
    until(Duration::from_secs(240), "all runs but one", || {
        largest = largest.max(local_reads(&fixture, &last).len());
        fixture.records(".done.json").len() == 19
    });
    until(Duration::from_secs(60), "the end of the cleanup", || {
        left = local_reads(&fixture, &last);
        left.is_empty()
    });
    assert_eq!(counting(&worker), command, "one command did it all");
    // At most what a worker takes at once: an archive and trimmed reads for each.
    assert!(largest <= 20, "{largest} files of reads at once");
    fixture.server.release(&origin(&last));
    let mut worker = worker;
    assert!(worker.0.wait().unwrap().success());
    assert_eq!(fixture.status()["done"], 20);
}

/// Collected runs without their reads: samples come from the classes, from a summary, or a
/// run has neither.
fn test_isoforms(project: &Path) {
    let analysis = [
        "deseq2",
        "--design",
        "~ condition",
        "--contrast",
        "condition",
        "B",
        "A",
    ];
    let paths = rnaa_storage::ProjectPaths::new(project);
    let counted = [RUNS[0], RUNS[1], RUNS[3], RUNS[4]];
    let file = |run: usize, name: &str| paths.quant_run_dir(counted[run]).join(name);
    let isoforms = || -> (Value, Vec<u8>) {
        let db = rnaa_storage::Database::open(project).unwrap();
        let paths = paths.with_generation_heads(&db).unwrap();
        let results = paths.de_project_dir(db.project_id());
        let manifest: Value = read_json(results.join("deseq2_manifest.json"));
        let table = fs::read(results.join("isoforms_condition_B_vs_A.h5")).unwrap();
        (manifest["parameters"]["isoforms"].clone(), table)
    };
    let plan = checked_output(project, &[&analysis[..], &["--dry-run"]].concat());
    let plan = String::from_utf8_lossy(&plan.stdout).into_owned();
    assert!(
        plan.contains("after 64 bootstrap samples are drawn for each of 4 runs"),
        "{plan}"
    );

    success(project, &analysis);
    let (summary, from_classes) = isoforms();
    for run in counted {
        let drawn = &summary["bootstraps"][run];
        assert_eq!(drawn["samples"], 64, "{summary}");
        assert_eq!(drawn["source"], "classes");
        assert!(drawn["seed"].is_string());
    }

    // The same numbers from a summary give the same tables.
    let drawn = project.join("bootstraps");
    let kept = fs::read_dir(drawn.join(counted[1]))
        .unwrap()
        .next()
        .unwrap();
    fs::copy(kept.unwrap().path(), file(1, "bootstrap_summary.h5")).unwrap();
    success(project, &analysis);
    let (summary, table) = isoforms();
    assert_eq!(summary["bootstraps"][counted[1]]["source"], "summary");
    assert_eq!(summary["bootstraps"][counted[0]]["source"], "classes");
    assert!(table == from_classes);

    // Classes of another run are refused, although nothing else is wrong with them.
    let own = fs::read(file(2, "classes.kec")).unwrap();
    fs::copy(file(3, "classes.kec"), file(2, "classes.kec")).unwrap();
    let output = command(project, &analysis);
    let error = String::from_utf8_lossy(&output.stderr).into_owned();
    let reason = format!("the classes of {}", counted[2]);
    assert!(!output.status.success());
    assert!(error.contains(&reason), "{error}");
    // The tests of genes do not depend on them, and are published.
    assert!(error.contains("the results of the genes are complete"));
    let genes = || -> (Value, Vec<u8>, bool) {
        let db = rnaa_storage::Database::open(project).unwrap();
        let paths = paths.with_generation_heads(&db).unwrap();
        let results = paths.de_project_dir(db.project_id());
        let manifest: Value = read_json(results.join("deseq2_manifest.json"));
        let table = fs::read(results.join("de_condition_B_vs_A.h5")).unwrap();
        let isoforms = results.join("isoforms_condition_B_vs_A.h5").exists();
        (manifest["parameters"].clone(), table, isoforms)
    };
    let missing = || {
        let status = checked_output(project, &["status"]).stdout;
        String::from_utf8_lossy(&status).contains("isoforms are missing")
    };
    let (parameters, alone, isoforms_exist) = genes();
    assert!(!isoforms_exist && parameters["isoforms"].is_null());
    assert!(
        parameters["isoforms_failed"]
            .as_str()
            .unwrap()
            .contains(&reason)
    );
    assert!(missing());
    fs::write(file(2, "classes.kec"), own).unwrap();
    // The same command completes the result.
    success(project, &analysis);
    let (parameters, again, isoforms_exist) = genes();
    assert!(isoforms_exist && parameters["isoforms_failed"].is_null());
    assert!(!missing() && again == alone);

    // A run may have neither, and another number of samples needs no reads.
    fs::remove_file(file(0, "classes.kec")).unwrap();
    let db = rnaa_storage::Database::open(project).unwrap();
    configure_project(&paths, &db, |config| config.deseq2.bootstraps = Some(20));
    success(project, &analysis);
    let (summary, _) = isoforms();
    assert_eq!(summary["bootstrapped_runs"], 3, "{summary}");
    assert!(summary["bootstraps"][counted[0]].is_null());
    assert_eq!(summary["bootstraps"][counted[1]]["samples"], 64);
    assert_eq!(summary["bootstraps"][counted[2]]["samples"], 20);
}

/// Whether each collected run passes the trimming limits of the project.
fn quality(project: &Path) -> Vec<bool> {
    let db = rnaa_storage::Database::open(project).unwrap();
    let decisions = db.eligibilities_for(RUNS.into_iter()).unwrap();
    decisions
        .into_values()
        .map(|decision| decision.descriptor.eligible())
        .collect()
}

#[test]
fn two_workers_count_every_run_once_and_the_project_collects_them() {
    let fixture = Fixture::new();
    let project = fixture.project();
    let broken = format!("/{}.fastq", RUNS[2]);
    fixture
        .server
        .origin(&broken, b"nothing".to_vec(), Some("\"v2\""), 404);
    let workers = [(); 2].map(|()| fixture.work(&["--connections", "4"]).spawn().unwrap());
    // Without the failed run, nothing is left to wait for.
    let output = workers.map(|worker| finish(worker, &fixture)).concat();
    assert_eq!(output.matches("done\tSRR").count(), 4, "{output}");
    assert_eq!(fixture.records(".done.json").len(), 4);
    let status = fixture.status();
    assert_eq!(status["done"], 4, "{status}");
    assert_eq!(status["runs"], 5);
    assert_eq!(status["failed"], 1, "{status}\n{}", fixture.logs());
    assert_eq!(status["failures"][0]["run"], RUNS[2]);
    assert!(status["workers"].as_array().unwrap().is_empty());
    // The disk of the node is free again.
    let local = fs::read_dir(fixture.root.path().join("local")).unwrap();
    let names = local.map(|entry| entry.unwrap().file_name());
    assert_eq!(names.collect::<Vec<_>>(), [".rnaa-queue-disk.lock"]);

    success(&project, &["queue", "collect", fixture.queue()]);
    let output = checked_output(&project, &["queue", "collect", fixture.queue()]);
    let text = String::from_utf8_lossy(&output.stdout);
    assert!(text.contains("already_counted\t4"), "{text}");
    let run = fixture.queue.join("runs").join(RUNS[0]);
    let counts = fs::read_to_string(run.join("gene_counts.tsv")).unwrap();
    assert!(counts.lines().count() > 10, "{counts}");
    let sum = |text: &str, column: usize| -> f64 {
        let rows = text.lines().skip(1);
        rows.map(|row| row.split('\t').nth(column).unwrap().parse::<f64>().unwrap())
            .sum()
    };
    let collected = rnaa_storage::ProjectPaths::new(&project).quant_run_dir(RUNS[0]);
    let abundance = fs::read_to_string(collected.join("abundance.tsv")).unwrap();
    assert!((sum(&abundance, 3) - sum(&counts, 2)).abs() < 1e-6);
    assert!(collected.join("classes.kec").exists());
    for name in ["abundance.h5", "classes.kec", "manifests"] {
        assert!(run.join(name).exists(), "{name}");
    }

    // One file of classes for the study, from runs that were counted elsewhere.
    let classes = project.join("classes");
    success(
        &project,
        &["export", "--classes", classes.to_str().unwrap()],
    );
    let merged: Vec<_> = fs::read_dir(&classes).unwrap().flatten().collect();
    assert_eq!(merged.len(), 1);
    let merged = kallistors::classes::ClassFile::open(&merged[0].path()).unwrap();
    assert_eq!(merged.sample_names().len(), 4);
    assert!(merged.reference().unwrap().is_some());

    // Its trimming limits hold for them, and nothing is counted again.
    let status = json_output(&project, &["status", "--json"]);
    assert_eq!(status["state_counts"]["QUANT_DONE"], 4, "{status}");
    assert_eq!(quality(&project), [true, true, false, true, true]);

    test_isoforms(&project);

    // Put back by hand, the run goes on when its file is there.
    let transcripts = reads(&["ACGTTGCA".repeat(40)], 1);
    fixture
        .server
        .origin(&broken, transcripts, Some("\"v3\""), 200);
    success(
        fixture.root.path(),
        &["queue", "retry", fixture.queue(), RUNS[2]],
    );
    assert_eq!(fixture.status()["waiting"], 1, "{}", fixture.status());
}

#[test]
fn runs_with_a_higher_priority_come_first_and_the_next_queue_follows() {
    let fixture = Fixture::new();
    let root = fixture.root.path();
    let order = root.join("order.tsv");
    let prioritize = |queue: &Path, table: &str| {
        fs::write(&order, table).unwrap();
        let files = [queue, &order].map(|path| path.to_str().unwrap());
        command(root, &["queue", "prioritize", files[0], files[1]])
    };
    let refused = prioritize(&fixture.queue, "run_accession\tpriority\nSRR1\t3\n");
    assert!(String::from_utf8_lossy(&refused.stderr).contains("not in this queue: SRR1"));
    // A second table changes only what it names.
    let table = format!("run\tpriority\tgroup\n{}\t10\tfirst\n", RUNS[4]);
    assert!(prioritize(&fixture.queue, &table).status.success());
    let table = format!("group\trun_accession\npilot\t{}\n", RUNS[4]);
    assert!(prioritize(&fixture.queue, &table).status.success());
    let table = format!("run\tpriority\tgroup\n{}\t5\tpilot\n", RUNS[2]);
    assert!(prioritize(&fixture.queue, &table).status.success());

    // The other queue holds the same runs.
    let other = root.join("other");
    let other = other.to_str().unwrap();
    let order = order.to_str().unwrap();
    success(
        &fixture.project(),
        &["queue", "create", other, "--priority", order],
    );
    let worker = fixture.work(&["--files", "1", other]).spawn().unwrap();
    let output = finish(worker, &fixture);
    assert_eq!(output.matches("done\tSRR").count(), 10, "{output}");

    assert_eq!(fixture.claimed()[..2], [RUNS[4], RUNS[2]]);
    let status = fixture.status();
    let pilot = &status["groups"]["pilot"];
    assert_eq!((&pilot["runs"], &pilot["done"]), (&2.into(), &2.into()));
    assert_eq!(pilot["priority"], 10);
    assert_eq!(status["groups"][""]["done"], 3);
    // Nothing is left, so that no worker starts.
    let worker = fixture.work(&[other]).spawn().unwrap();
    assert_eq!(finish(worker, &fixture).matches("nothing_left").count(), 2);
    assert_eq!(
        fixture.status()["ended_workers"].as_array().unwrap().len(),
        1
    );
}

#[test]
fn a_group_that_is_begun_can_be_completed_first() {
    let fixture = Fixture::new();
    let order = fixture.root.path().join("order.tsv");
    let mut table = String::from("run\tgroup\n");
    for (run, group) in RUNS.iter().zip(["a", "b", "c", "d", "a"]) {
        writeln!(table, "{run}\t{group}").unwrap();
    }
    fs::write(&order, table).unwrap();
    // All downloads have the same size in the list, so that their order is known.
    let runs = fixture.queue.join("runs.tsv");
    let list: String = RUNS.iter().map(|run| format!("{run}\t1000000\n")).collect();
    fs::write(&runs, format!("run_accession\tdownload_bytes\n{list}")).unwrap();
    let order = order.to_str().unwrap();
    let arguments = ["queue", "prioritize", fixture.queue(), order];
    let arguments = [&arguments[..], &["--complete-groups"]].concat();
    success(fixture.root.path(), &arguments);
    finish(fixture.work(&["--files", "1"]).spawn().unwrap(), &fixture);
    // Two are taken at once. Then the rest of `a` comes before new groups.
    let place = |run: &str| fixture.claimed().iter().position(|other| other == run);
    assert_eq!(place(RUNS[4]), Some(2), "{:?}", fixture.claimed());
}

#[test]
fn a_worker_with_too_small_a_disk_takes_no_run() {
    let fixture = Fixture::new();
    let runs = fixture.queue.join("runs.tsv");
    let text = fs::read_to_string(&runs).unwrap();
    let large = |line: &str| match line.split_once('\t') {
        Some((run, _)) if run.starts_with("SRR") => format!("{run}\t99000000000\n"),
        _ => format!("{line}\n"),
    };
    fs::write(&runs, text.lines().map(large).collect::<String>()).unwrap();
    let output = fixture.work(&[]).output().unwrap();
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(error.contains("too little for the 5 run(s)"), "{error}");
    assert!(fixture.records("").is_empty());
    assert_eq!(fixture.status()["waiting"], 5);
}

// macOS compresses the memory that this test holds.
// macOS compresses the memory that this test holds.
