//! Workers and commands that end before their runs do.
use super::*;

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
pub(super) fn counting(worker: &Worker) -> Option<String> {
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

pub(super) fn signal_counting(worker: &Worker, signal: &str) {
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
