//! What workers tell while they work, and how they end one by one.
use super::*;

/// Runs in the order in which workers take them.
fn order(fixture: &Fixture) -> Vec<String> {
    let runs = fs::read_to_string(fixture.queue.join("runs.tsv")).unwrap();
    let runs = runs.lines().skip(1);
    runs.map(|line| line.split('\t').next().unwrap().to_owned())
        .collect()
}

fn claims(fixture: &Fixture) -> usize {
    fs::read_dir(fixture.queue.join("claims")).unwrap().count()
}

#[test]
fn a_worker_with_a_slow_network_is_named_while_it_works() {
    let fixture = Fixture::with_runs(4);
    let runs = order(&fixture);
    // Each worker takes two runs.
    for (index, run) in runs.iter().enumerate() {
        let speed = if index < 2 { 4_000 } else { 40_000 };
        fixture.server.trickle(&origin(run), speed);
    }
    let start = |taken| {
        let worker = fixture.work(&["--files", "1"]).spawn().unwrap();
        until(Duration::from_secs(60), "claimed runs", || {
            claims(&fixture) == taken
        });
        worker
    };
    let (slow, fast) = (start(2), start(4));
    let mut status = Value::Null;
    until(Duration::from_secs(120), "a slow worker", || {
        status = fixture.status();
        status["slow_workers"].is_array()
    });
    let found = &status["slow_workers"];
    assert_eq!(found.as_array().unwrap().len(), 1, "{found}");
    let suffix = format!("-{}", slow.id());
    assert!(found[0]["worker"].as_str().unwrap().ends_with(&suffix));
    let speed = found[0]["megabytes_per_second"].as_f64().unwrap();
    assert!((0.002..0.008).contains(&speed), "{speed}");
    let live = &status["workers"][0]["live"];
    assert_eq!(live["downloading"], 1, "{live}");
    assert_eq!(live["not_begun"], 1, "{live}");
    assert_eq!(live["connections"], 1, "{live}");
    let output = checked_output(fixture.root.path(), &["queue", "status", fixture.queue()]);
    let text = String::from_utf8(output.stderr).unwrap();
    assert!(text.contains("consider another node"), "{text}");
    for run in &runs {
        fixture.server.release(&origin(run));
    }
    finish(slow, &fixture);
    finish(fast, &fixture);
    assert_eq!(fixture.status()["done"], 4);
}
