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

/// The worker that finished a run.
fn owner(fixture: &Fixture, run: &str) -> String {
    let done = fixture.records(".done.json");
    let mut records = done
        .iter()
        .filter(|name| name.starts_with(&format!("{run}.")));
    let name = records.next().expect("the run is done");
    assert_eq!(records.next(), None, "{run} was counted twice");
    let record: Value = read_json(fixture.queue.join("records").join(name));
    record["worker"].as_str().unwrap().to_owned()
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

#[test]
fn a_drained_worker_finishes_what_it_has_begun() {
    let fixture = Fixture::with_runs(8);
    let runs = order(&fixture);
    let (begun, others) = runs.split_at(5);
    for run in &begun[3..] {
        fixture.server.hold(&origin(run), 500_000);
    }
    let first = fixture.work(&["--files", "2"]).spawn().unwrap();
    // Three are counted, two arrive, and one waits for them.
    until(Duration::from_secs(120), "three runs", || {
        fixture.records(".done.json").len() == 3 && claims(&fixture) == 6
    });
    let pid = i32::try_from(first.id()).unwrap();
    // SAFETY: the child was not waited for, so that the number is its own.
    assert_eq!(unsafe { libc::kill(pid, libc::SIGUSR1) }, 0);
    until(Duration::from_secs(60), "a returned run", || {
        !fixture.records(".returned.json").is_empty()
    });
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.records(".done.json").len(), 6);
    for run in &begun[3..] {
        fixture.server.release(&origin(run));
    }
    let id = format!("-{}", first.id());
    finish(first, &fixture);
    let status = fixture.status();
    for worker in status["ended_workers"].as_array().unwrap() {
        let drained = worker["id"].as_str().unwrap().ends_with(&id);
        let reason = if drained { "ending" } else { "no_runs_left" };
        assert_eq!(worker["live"]["waits_for"], reason, "{worker}");
    }
    assert_eq!(fixture.records(".returned.json").len(), 1);
    for run in begun {
        assert!(owner(&fixture, run).ends_with(&id));
    }
    for run in others {
        assert!(!owner(&fixture, run).ends_with(&id));
    }
}

#[test]
fn downloads_that_have_just_begun_can_go_back_too() {
    let fixture = Fixture::with_runs(2);
    let runs = order(&fixture);
    fixture.server.hold(&origin(&runs[0]), 900_000);
    fixture.server.hold(&origin(&runs[1]), 100_000);
    let worker = fixture.work(&["--files", "2"]).spawn().unwrap();
    until(Duration::from_secs(60), "two downloads", || {
        let status = fixture.status();
        status["workers"][0]["live"]["downloading"] == 2
    });
    let drain = |name: &str, share: &str| {
        let arguments = ["queue", "drain", fixture.queue(), name];
        let arguments = [&arguments[..], &["--now-if-under", share]].concat();
        command(fixture.root.path(), &arguments)
    };
    assert!(!drain("another", "0.5").status.success());
    let status = fixture.status();
    let node = status["workers"][0]["node"].as_str().unwrap();
    let output = drain(node, "0.5");
    assert!(output.status.success(), "{output:?}");
    until(Duration::from_secs(60), "a returned run", || {
        !fixture.records(".returned.json").is_empty()
    });
    fixture.server.release(&origin(&runs[0]));
    finish(worker, &fixture);
    assert_eq!(
        fixture.records(".done.json"),
        [format!("{}.1.done.json", runs[0])]
    );
    let returned = [format!("{}.1.returned.json", runs[1])];
    assert_eq!(fixture.records(".returned.json"), returned);
    // The next worker takes it without delay.
    fixture.server.release(&origin(&runs[1]));
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.status()["done"], 2);
}

/// `mount -t tmpfs -o size=200m tmpfs DIR; RNAA_SMALL_DISK=DIR cargo test ... -- --ignored`
#[test]
#[ignore = "needs RNAA_SMALL_DISK, a filesystem of 200 MB"]
fn workers_on_a_small_disk_leave_room_for_others() {
    let disk = PathBuf::from(std::env::var("RNAA_SMALL_DISK").unwrap());
    let free = || rnaa_storage::resources::available_disk_bytes(&disk).unwrap();
    let fixture = Fixture::with_runs(20);
    let mut workers = [(); 3].map(|()| {
        let options = ["--files", "4", "--keep-free", "0.17", "--local"];
        let command = &mut fixture.work(&options);
        Worker(command.arg(&disk).spawn().unwrap())
    });
    let (mut least, mut short) = (u64::MAX, false);
    until(Duration::from_secs(240), "all runs", || {
        least = least.min(free());
        short |= !fixture.records(".done.json").is_empty()
            && fixture.status()["workers"]
                .as_array()
                .unwrap()
                .iter()
                .any(|worker| worker["live"]["short_of_disk"] == true);
        let ends = |worker: &mut Worker| worker.0.try_wait().unwrap().is_some();
        workers.iter_mut().all(ends)
    });
    println!("least free: {} MB; short: {short}", least >> 20);
    assert_eq!(fixture.records(".json").len(), 20, "no attempt failed");
    assert_eq!(fixture.records(".done.json").len(), 20);
    assert!(least >= (0.17 * f64::from(1 << 30)) as u64, "{least}");
}
