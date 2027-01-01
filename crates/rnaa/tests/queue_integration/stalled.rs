//! A counting command that does nothing any more.
#![cfg(target_os = "linux")]
use super::*;
use rnaa_storage::Database;

/// Stop the counting command while it has `run` in work.
fn freeze(fixture: &Fixture, worker: &Worker, run: &str, before: &str) -> String {
    let steps = [RunState::PreprocessRunning, RunState::QuantRunning];
    let local = fixture.root.path().join("local");
    let in_work = || {
        // The workers of a node also keep an account of its disk there.
        let places = fs::read_dir(&local).ok()?.flatten();
        let project = places
            .map(|place| place.path().join("project"))
            .find(|project| project.is_dir())?;
        let db = Database::open(&project).ok()?;
        let runs = db.list_active_runs_for_progress().ok()?;
        let found = runs.into_iter().find(|found| found.run_accession == run)?;
        steps.contains(&found.state).then_some(())
    };
    let signal = |signal: &str, command: &str| {
        Command::new("kill")
            .args([signal, command])
            .status()
            .unwrap();
    };
    rnaa_runtime::test_wait::until_some(
        Duration::from_secs(120),
        || format!("{run} was not in work\n{}", fixture.logs()),
        || {
            in_work()?;
            let command = counting(worker).filter(|command| command != before)?;
            signal("-STOP", &command);
            if in_work().is_none() {
                signal("-CONT", &command);
                return None;
            }
            Some(command)
        },
    )
}

#[test]
fn a_run_that_does_nothing_is_ended_twice_and_then_recorded() {
    // Long enough in work to be caught.
    let fixture = Fixture::with_reads(3, |transcripts, run| {
        reads(transcripts, run).repeat(if run == 0 { 25 } else { 1 })
    });
    let stuck = RUNS[0];
    let mut worker = Worker(fixture.work(&["--stalled-after", "5"]).spawn().unwrap());
    let first = freeze(&fixture, &worker, stuck, "");
    let second = freeze(&fixture, &worker, stuck, &first);
    assert_ne!(first, second);
    until(Duration::from_secs(120), "the end of the worker", || {
        worker.0.try_wait().unwrap().is_some()
    });
    let status = fixture.status();
    assert_eq!(status["done"], 2, "{status}\n{}", fixture.logs());
    assert_eq!(status["failed_by_class"]["stalled"], 1, "{status}");
    let attempts = serde_json::json!({"done": 2, "stalled": 1});
    assert_eq!(status["attempts"], attempts);
    let record: Value = read_json(
        fixture
            .queue
            .join("records")
            .join(format!("{stuck}.1.needs_setting.json")),
    );
    assert_eq!(record["outcome"], "stalled");
    let reason = record["reason"].as_str().unwrap();
    assert!(reason.contains("also when the reads went through files"));

    // It is not tried again by itself, but on request.
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.records(".json").len(), 3);
    success(fixture.root.path(), &["queue", "retry", fixture.queue()]);
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.status()["done"], 3, "{}", fixture.logs());
}
