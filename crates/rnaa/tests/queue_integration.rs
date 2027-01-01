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
#[path = "queue_integration/live.rs"]
mod live;
#[path = "queue_integration/stalled.rs"]
mod stalled;

const RUNS: [&str; 5] = [
    "SRR9000001",
    "SRR9000002",
    "SRR9000003",
    "SRR9000004",
    "SRR9000005",
];

fn run_name(index: usize) -> String {
    format!("SRR90000{:02}", index + 1)
}

fn origin(run: &str) -> String {
    format!("/{run}.fastq")
}

struct Fixture {
    root: tempfile::TempDir,
    server: Server,
    queue: PathBuf,
}

fn reads(transcripts: &[String], run: usize) -> Vec<u8> {
    let mut text = String::new();
    let mut state = run as u64 + 1;
    for index in 0..6000 {
        // Uneven, and different in each run, so that dispersions can be estimated.
        let mut random = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % transcripts.len()
        };
        let transcript = &transcripts[random().min(random())];
        let start = (index * 37) % (transcript.len() - 90);
        let read = &transcript[start..start + 90];
        writeln!(text, "@r{index}\n{read}\n+\n{}", "I".repeat(90)).unwrap();
    }
    text.into_bytes()
}

impl Fixture {
    /// A project whose runs are resolved, and none of them downloaded.
    fn new() -> Self {
        Self::with_runs(RUNS.len())
    }

    fn with_runs(count: usize) -> Self {
        Self::with_reads(count, reads)
    }

    /// An archive in place of FASTQ text has pairs.
    fn with_reads(count: usize, reads: impl Fn(&[String], usize) -> Vec<u8>) -> Self {
        let root = tempfile::tempdir().unwrap();
        let project = root.path().join("project");
        let server = Server::new();
        let (paths, db) = TestProject::new(&project).parts();
        let mut state = 71;
        let transcripts: Vec<_> = (0..200)
            .map(|_| fixture_sequence(700, &mut state))
            .collect();
        configure_project(&paths, &db, |config| {
            let (mut fasta, mut gtf) = (String::new(), String::new());
            for (index, sequence) in transcripts.iter().enumerate() {
                writeln!(fasta, ">tx{index}\n{sequence}").unwrap();
                writeln!(gtf, "chr1\tx\ttranscript\t1\t700\t.\t+\t.\tgene_id \"G{}\"; transcript_id \"tx{index}\";", index / 2).unwrap();
            }
            write_reference_sources(&project, config, &fasta, &gtf);
            config.resources.pool_root = root.path().join("pool").display().to_string();
            config.resources.disk_headroom_mb = 64;
            config.resources.cpu_threads = 2;
            config.download.retries = 0;
            config.quant.preprocess = true;
            config.deseq2.design = "~ condition".into();
        });
        let names: Vec<_> = (0..count).map(run_name).collect();
        let mut arguments = vec!["add"];
        arguments.extend(names.iter().map(String::as_str));
        success(&project, &arguments);
        let runs: Vec<_> = names
            .iter()
            .enumerate()
            .map(|(index, run)| {
                let path = origin(run);
                let reads = reads(&transcripts, index);
                let archive = reads.starts_with(b"NCBI");
                server.origin(&path, reads, Some("\"v1\""), 200);
                let name = format!("{run}.{}", if archive { "sra" } else { "fastq" });
                let mut file = server.remote(&project, &path, &name, true);
                let mut record = RunRecord {
                    metadata: [("condition".into(), ["A", "B"][index % 2].into())].into(),
                    ..run_record(db.project_id(), "SRP900000", run, RunState::Resolved)
                };
                if archive {
                    file.kind = RemoteFileKind::Sra;
                    record.library_layout = LibraryLayout::Paired;
                }
                record.remote_files = vec![file];
                record
            })
            .collect();
        let known = root.path().join("known.json");
        fs::write(&known, serde_json::to_vec(&runs).unwrap()).unwrap();
        success(&project, &["resolve", "--known", known.to_str().unwrap()]);
        success(&project, &["refs", "prepare"]);
        let queue = root.path().join("queue");
        let fixture = Self {
            root,
            server,
            queue,
        };
        success(&project, &["queue", "create", fixture.queue()]);
        fixture
    }

    fn queue(&self) -> &str {
        self.queue.to_str().unwrap()
    }

    fn project(&self) -> PathBuf {
        self.root.path().join("project")
    }

    fn work(&self, options: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_rnaa"));
        command
            .args(["queue", "work", self.queue()])
            .args(["--cpu-threads", "2", "--disk", "8"])
            .args(options)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        if !options.contains(&"--memory") {
            command.args(["--memory", "4"]);
        }
        for name in ["SLURM_JOB_ID", "SLURM_JOB_END_TIME"] {
            command.env_remove(name);
        }
        if !options.contains(&"--local") {
            let local = self.root.path().join("local");
            command.args(["--keep-free", "0.5", "--local"]).arg(local);
        }
        command
    }

    fn status(&self) -> Value {
        let output = checked_output(
            self.root.path(),
            &["queue", "status", self.queue(), "--json"],
        );
        serde_json::from_slice(&output.stdout).unwrap()
    }

    fn records(&self, ending: &str) -> Vec<String> {
        let mut names: Vec<_> = fs::read_dir(self.queue.join("records"))
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .filter(|name| name.ends_with(ending))
            .collect();
        names.sort();
        names
    }

    /// Counted runs in the order in which they were taken.
    fn claimed(&self) -> Vec<String> {
        let records = self.records(".done.json");
        let records = records.iter().map(|name| {
            let record: Value = read_json(self.queue.join("records").join(name));
            let text = |field: &str| record[field].as_str().unwrap().to_owned();
            (text("claimed_at"), text("run"))
        });
        let mut claims: Vec<_> = records.collect();
        claims.sort();
        claims.into_iter().map(|(_, run)| run).collect()
    }

    fn logs(&self) -> String {
        let mut text = String::new();
        for entry in fs::read_dir(self.queue.join("logs")).unwrap() {
            text += &fs::read_to_string(entry.unwrap().path()).unwrap();
        }
        text
    }
}

#[track_caller]
fn finish(child: std::process::Child, fixture: &Fixture) -> String {
    let output = child.wait_with_output().unwrap();
    let text = String::from_utf8_lossy(&output.stdout).into_owned();
    assert!(
        output.status.success(),
        "{text}\n{}\n{}",
        String::from_utf8_lossy(&output.stderr),
        fixture.logs()
    );
    text
}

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
fn runs_of_a_lost_worker_are_taken_over_and_a_stopped_one_gives_them_back() {
    let fixture = Fixture::new();
    // Downloads never end while the origin is away, so both workers are at work.
    let lost = "node-gone-1";
    fs::write(
        fixture.queue.join("claims/SRR9000001.1"),
        format!("{lost}\n"),
    )
    .unwrap();
    let old = SystemTime::now() - Duration::from_secs(3600);
    fs::File::options()
        .write(true)
        .open(fixture.queue.join("claims/SRR9000001.1"))
        .unwrap()
        .set_modified(old)
        .unwrap();
    let mut worker = Worker(fixture.work(&[]).spawn().unwrap());
    until(Duration::from_secs(120), "a counted run", || {
        assert!(worker.0.try_wait().unwrap().is_none(), "{}", fixture.logs());
        !fixture.records(".done.json").is_empty()
    });
    // Batch systems announce the end of a job this way.
    let terminated = Command::new("kill")
        .args(["-TERM", &worker.0.id().to_string()])
        .status()
        .unwrap();
    assert!(terminated.success());
    worker.0.wait().unwrap();
    // The end came in the middle of a counting command, which is accounted for.
    let status = fixture.status();
    assert!(status["unused_cpu_share"].is_number(), "{status}");
    let claimed = fs::read_dir(fixture.queue.join("claims")).unwrap().count();
    let ended = fixture.records(".done.json").len() + fixture.records(".returned.json").len();
    assert_eq!(claimed, ended + 1, "{:?}", fixture.records(""));

    success(fixture.root.path(), &["queue", "stop", fixture.queue()]);
    let output = finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(output.contains("worker_done\t0"), "{output}");
    success(fixture.root.path(), &["queue", "retry", fixture.queue()]);
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    let status = fixture.status();
    assert_eq!(status["done"], 5, "{status}");
    let first: Value = read_json(fixture.queue.join("records/SRR9000001.2.done.json"));
    assert_eq!(first["attempt"], 2);
}

/// The command of a worker that counts runs.
fn counting(worker: &Worker) -> Option<String> {
    let parent = worker.0.id().to_string();
    let output = Command::new("ps")
        .args(["-A", "-o", "pid=,ppid=,args="])
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&output.stdout).into_owned();
    let line = text.lines().find(|line| {
        line.split_whitespace().nth(1) == Some(&parent) && line.contains("run --until quant")
    })?;
    line.split_whitespace().next().map(str::to_owned)
}

fn signal_counting(worker: &Worker, signal: &str) {
    until(Duration::from_secs(60), "a counting command", || {
        counting(worker).is_some()
    });
    // It may have ended meanwhile, if it had nothing left to do.
    let _ = Command::new("kill")
        .args([signal, &counting(worker).unwrap_or_default()])
        .status();
}

#[test]
fn a_worker_that_cannot_count_stops_and_its_runs_lose_nothing() {
    let fixture = Fixture::new();
    let mut sick = Worker(fixture.work(&[]).spawn().unwrap());
    // As on a processor that lacks an instruction of the program.
    signal_counting(&sick, "-ILL");
    let ended = sick.0.wait().unwrap();
    assert!(!ended.success());
    let given = fixture.records(".worker_failed.json");
    assert!(!given.is_empty(), "{}", fixture.logs());
    let record: Value = read_json(fixture.queue.join("records").join(&given[0]));
    let reason = record["reason"].as_str().unwrap();
    assert!(reason.contains("used an instruction"), "{reason}");
    let text = checked_output(fixture.root.path(), &["queue", "status", fixture.queue()]);
    let text = String::from_utf8_lossy(&text.stdout);
    assert!(text.contains("worker_stopped\t"), "{text}");
    assert_eq!(fixture.status()["waiting"], 5);

    // One attempt each is allowed, and the lost ones do not count.
    let path = fixture.queue.join("queue.json");
    let mut description: Value = read_json(&path);
    description["max_attempts"] = 1.into();
    fs::write(&path, description.to_string()).unwrap();
    let metrics = fixture.root.path().join("metrics.json");
    let mut healthy = fixture.work(&[]);
    healthy.env("RNAA_METRICS_JSON", &metrics);
    finish(healthy.spawn().unwrap(), &fixture);
    let status = fixture.status();
    assert_eq!(status["done"], 5, "{status}");
    assert_eq!(status["attempts"]["worker_failed"], given.len());
    assert!(status["unused_cpu_share"].is_number(), "{status}");
    assert_eq!(status["ended_workers"].as_array().unwrap().len(), 2);

    // The worker reports like `rnaa run`, and each record has its own part.
    let used = &read_json::<Value>(&metrics)["utilisation"];
    assert_eq!(used["processors"]["budget_threads"], 2, "{used}");
    assert!(used["network"]["bytes"].as_u64().unwrap() > 0, "{used}");
    assert!(used["peak_memory_bytes"].as_u64().unwrap() > 0, "{used}");
    assert_eq!(used["runs"].as_object().unwrap().len(), 5, "{used}");
    for name in fixture.records(".done.json") {
        let record: Value = read_json(fixture.queue.join("records").join(&name));
        assert!(record["steps"]["mapping"].is_number(), "{record}");
    }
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

#[test]
fn an_interrupted_or_failed_run_goes_on_in_the_same_worker() {
    let fixture = Fixture::new();
    let path = format!("/{}.fastq", RUNS[1]);
    let body = fixture.server.body(&path);
    fixture
        .server
        .origin(&path, b"away".to_vec(), Some("\"v1\""), 503);
    let worker = Worker(fixture.work(&[]).spawn().unwrap());
    // A command that is killed in the middle of its work is started again.
    signal_counting(&worker, "-KILL");
    let failed = format!("{}.1.temporary.json", RUNS[1]);
    until(Duration::from_secs(120), "the failed run", || {
        fixture.records(".temporary.json").contains(&failed)
    });
    fixture.server.origin(&path, body, Some("\"v1\""), 200);
    // It is taken again after a while, which has passed now.
    let old = SystemTime::now() - Duration::from_secs(3600);
    fs::File::options()
        .write(true)
        .open(fixture.queue.join("records").join(&failed))
        .unwrap()
        .set_modified(old)
        .unwrap();
    until(Duration::from_secs(120), "all runs", || {
        fixture.records(".done.json").len() == 5
    });
    let first: Value = read_json(
        fixture
            .queue
            .join("records")
            .join(format!("{}.2.done.json", RUNS[1])),
    );
    let failed: Value = read_json(fixture.queue.join("records").join(&failed));
    assert_eq!(first["worker"], failed["worker"]);
    // Nothing else was held against a run.
    assert_eq!(fixture.records(".json").len(), 6, "{}", fixture.logs());
}

// macOS compresses the memory that this test holds.
#[cfg(target_os = "linux")]
#[test]
fn memory_of_earlier_runs_is_not_held_against_a_small_run() {
    let fixture = Fixture::with_runs(3);
    // Another worker ended with this record.
    let blame = |version: &str| {
        let run = RUNS[0];
        let record = serde_json::json!({
            "schema_version": 1, "run": run, "attempt": 1, "outcome": "needs_resources",
            "stage": "quant", "needs": "memory", "worker": "another", "rnaa_version": version,
            "reason": "quantification reached its memory limit: this process uses 2100 MB of the 2048 MB",
            "limits": {"cpu_threads": 2, "memory_mb": 2048, "disk_mb": 8192},
            "claimed_at": "", "finished_at": "", "seconds": 1.0, "download_bytes": 1,
        });
        let name = format!("{run}.1.needs_resources.json");
        fs::write(fixture.queue.join("records").join(name), record.to_string()).unwrap();
    };
    blame("0.15.1");
    assert_eq!(fixture.status()["needs_larger_worker"][0], RUNS[0]);
    let text = checked_output(fixture.root.path(), &["queue", "status", fixture.queue()]);
    let text = String::from_utf8_lossy(&text.stdout);
    assert!(text.contains("needs_larger_worker\t1\t"), "{text}");
    // An older version could be wrong about it.
    blame("0.15.0");

    let mut worker = fixture.work(&["--memory", "2"]);
    worker.env("RNAA_TEST_HELD_MB", "2100");
    finish(worker.spawn().unwrap(), &fixture);
    let status = fixture.status();
    assert_eq!(status["done"], 3, "{status}\n{}", fixture.logs());
    let records = fixture.records(".json");
    assert_eq!(
        records.len(),
        4,
        "nothing is held against a run: {records:?}"
    );
    let logs = fixture.logs();
    assert!(logs.contains("a fresh one counts SRR9000"), "{logs}");
    let commands = &status["ended_workers"][0]["utilisation"]["commands"];
    assert!(commands.as_u64().unwrap() >= 2, "{commands}");
}

// macOS compresses the memory that this test holds.
#[cfg(target_os = "linux")]
#[test]
fn a_run_command_starts_afresh_when_its_memory_is_used_up() {
    let fixture = Fixture::with_runs(2);
    let settings = fixture.project().join("rnaa.toml");
    let text = fs::read_to_string(&settings).unwrap();
    let limited = text.replace("memory_mb = 0", "memory_mb = 2048");
    assert_ne!(text, limited);
    fs::write(&settings, limited).unwrap();
    let mut run = Command::new(env!("CARGO_BIN_EXE_rnaa"));
    run.arg("--root").arg(fixture.project());
    run.args(["run", "--until", "quant", "--no-resolve"]);
    let output = run.env("RNAA_TEST_HELD_MB", "2100").output().unwrap();
    let notes = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{notes}");
    assert!(
        notes.contains("note: the memory of this command"),
        "{notes}"
    );
    let counted = String::from_utf8_lossy(&output.stdout);
    assert!(counted.contains("quant_failed\t0"), "{counted}");
}

#[test]
fn a_run_that_trimming_excludes_is_recorded_once() {
    let fixture = Fixture::with_reads(4, |transcripts, run| {
        let reads = String::from_utf8(reads(transcripts, run)).unwrap();
        if run > 0 {
            return reads.into_bytes();
        }
        // One read of five cannot be used.
        let lines = reads.lines().enumerate().map(|(at, line)| match at % 20 {
            1 => format!("{}{}{}", &line[..40], "N".repeat(10), &line[50..]),
            _ => line.to_owned(),
        });
        (lines.collect::<Vec<_>>().join("\n") + "\n").into_bytes()
    });
    let bad = RUNS[0];
    let text = finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(text.contains("worker_failed\t0"), "{text}");
    assert!(text.contains("worker_excluded\t1"), "{text}");

    let status = fixture.status();
    assert_eq!(status["done"], 3, "{status}\n{}", fixture.logs());
    assert_eq!(status["failed_by_class"]["excluded_by_quality"], 1);
    let attempts = serde_json::json!({"done": 3, "excluded_by_quality": 1});
    assert_eq!(status["attempts"], attempts);
    // The name is one that older workers know, and they leave the run alone.
    let name = format!("{bad}.1.needs_setting.json");
    let records = fixture.records(".json");
    let own: Vec<_> = records
        .iter()
        .filter(|name| name.starts_with(bad))
        .collect();
    assert_eq!(own, [&name]);
    let record: Value = read_json(fixture.queue.join("records").join(name));
    assert_eq!(record["outcome"], "excluded_by_quality");
    assert_eq!(record["needs"], "quant.qc_gate");
    let reason = record["reason"].as_str().unwrap();
    assert!(
        reason.starts_with("too_many_n_rate 0.2000 > 0.1000. Of 6000"),
        "{reason}"
    );

    // Nobody takes it again, unless it is named.
    let retry = |runs: &[&str]| {
        let arguments = [&["queue", "retry", fixture.queue()], runs].concat();
        let output = checked_output(fixture.root.path(), &arguments);
        String::from_utf8(output.stdout).unwrap()
    };
    assert!(retry(&[]).contains("put_back\t0"));
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.records(".json").len(), 4);
    let settings = fixture.queue.join("rnaa.toml");
    let text = fs::read_to_string(&settings).unwrap();
    let changed = text.replace("max_too_many_n_rate = 0.1", "max_too_many_n_rate = 0.3");
    assert_ne!(text, changed);
    fs::write(&settings, changed).unwrap();
    assert!(retry(&[bad]).contains("put_back\t1"));
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    let status = fixture.status();
    assert_eq!(status["done"], 4, "{status}\n{}", fixture.logs());
    assert_eq!(status["failed"], 0);
}

#[test]
fn a_run_with_a_barcode_for_a_mate_is_excluded_before_it_is_decoded() {
    use rsra::fixture::{Read, archive};
    let pairs = |transcripts: &[String], length: usize| {
        let spot = |spot: usize| {
            let transcript = &transcripts[spot % transcripts.len()];
            let quality = "I".repeat(75);
            vec![
                Read::new(&transcript[..75], &quality),
                Read::new(&transcript[200..200 + length], &quality[..length]),
            ]
        };
        archive(&(0..3000).map(spot).collect::<Vec<_>>())
    };
    let fixture = Fixture::with_reads(2, |transcripts, run| pairs(transcripts, [8, 75][run]));
    let text = finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(text.contains("worker_excluded\t1"), "{text}");
    let status = fixture.status();
    let attempts = serde_json::json!({"done": 1, "excluded_by_quality": 1});
    assert_eq!(status["attempts"], attempts, "{}", fixture.logs());
    let name = format!("{}.1.needs_setting.json", RUNS[0]);
    let record: Value = read_json(fixture.queue.join("records").join(name));
    assert_eq!(record["outcome"], "excluded_by_quality");
    assert_eq!(record["stage"], "extract");
    let reason = record["reason"].as_str().unwrap();
    for part in [
        "pass_rate at most 0.0000 < 0.6000",
        "mate 2 has 8",
        "usually a barcode",
    ] {
        assert!(reason.contains(part), "{reason}");
    }
}
