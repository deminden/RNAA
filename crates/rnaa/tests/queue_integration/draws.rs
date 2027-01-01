//! Bootstrap samples that workers draw beside the counts.
use super::*;

#[test]
fn workers_draw_samples_and_never_lose_a_count_for_them() {
    let fixture = Fixture::with_runs(3);
    let project = fixture.project();
    let create = |options: &[&str]| {
        let arguments = [&["queue", "create", fixture.queue()], options].concat();
        command(&project, &arguments)
    };
    let work = || finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(create(&["--draws", "12"]).status.success());
    work();
    let status = fixture.status();
    assert_eq!(status["done"], 3);
    assert_eq!(status["draws"]["drawn"], 3, "{status}\n{}", fixture.logs());

    // The same as if they were drawn later, from the files of the run.
    let runs = fixture.queue.join("runs");
    let later = fixture.root.path().join("later");
    let [runs, target] = [&runs, &later].map(|path| path.to_str().unwrap());
    let arguments = [
        "export",
        "--draws",
        target,
        "--runs",
        runs,
        "--bootstraps",
        "12",
    ];
    success(&project, &arguments);
    let draws = fixture.queue.join("draws");
    for index in 0..3 {
        for kind in ["h5", "json"] {
            let name = format!("{}.{kind}", run_name(index));
            let read = |directory: &Path| fs::read(directory.join(&name)).unwrap();
            assert!(read(&draws) == read(&later), "{name}");
        }
    }

    // The runs of a sample are added up, and their own values are kept beside the sum.
    let table = fixture.root.path().join("samples.tsv");
    let [first, second, alone] = [0, 1, 2].map(run_name);
    let text = format!("run\tsample\n{first}\tS\n{second}\tS\n{alone}\tT\n");
    fs::write(&table, text).unwrap();
    let pooled = fixture.root.path().join("pooled");
    let [table, target] = [&table, &pooled].map(|path| path.to_str().unwrap());
    let arguments = [
        &[
            "export",
            "--draws",
            target,
            "--runs",
            runs,
            "--bootstraps",
            "12",
        ],
        &["--samples", table][..],
    ]
    .concat();
    success(&project, &arguments);
    assert!(!pooled.join("S.runs.h5").exists());
    let arguments = [&arguments[..], &["--per-run-values"]].concat();
    for kept in ["already_there\t1", "already_there\t2"] {
        let output = checked_output(&project, &arguments);
        let text = String::from_utf8(output.stdout).unwrap();
        assert!(text.contains(kept), "{text}");
    }
    assert!(!pooled.join("T.runs.h5").exists());
    let known: Value = read_json(pooled.join("S.json"));
    assert_eq!(known["per_run_values"]["file"], "S.runs.h5");
    let values = hdf5_pure::File::open(pooled.join("S.runs.h5")).unwrap();
    let names = values.dataset("runs").unwrap().read_string().unwrap();
    assert_eq!(names, [first, second.clone()]);
    let own = hdf5_pure::File::open(draws.join(format!("{second}.h5"))).unwrap();
    let floats = |file: &hdf5_pure::File, name: &str| {
        let values = file.dataset(name).unwrap().read::<f32>().unwrap();
        values
            .into_iter()
            .filter(|value| *value > 0.0)
            .collect::<Vec<_>>()
    };
    let [all, own] = [
        floats(&values, "draws"),
        floats(&own, "bootstrap_matrix/est_counts"),
    ];
    assert!(all.ends_with(&own), "{} {}", all.len(), own.len());

    let refused = create(&["--draws", "12", "--draw-seed", "5"]);
    let text = String::from_utf8_lossy(&refused.stderr).into_owned();
    assert!(
        text.contains("has 12 draws of each run with seed"),
        "{text}"
    );
    fs::remove_dir_all(&draws).unwrap();
    assert!(
        create(&["--draws", "12", "--draw-seed", "5"])
            .status
            .success()
    );
    // A job that only draws needs no worker, and one that fails harms no other.
    let classes = fixture
        .queue
        .join("runs")
        .join(run_name(1))
        .join("classes.kec");
    let whole = fs::read(&classes).unwrap();
    fs::write(&classes, &whole[..whole.len() / 2]).unwrap();
    let draw = [
        "queue",
        "draw",
        fixture.queue(),
        "--cpu-threads",
        "2",
        "--follow",
    ];
    let output = String::from_utf8(checked_output(&project, &draw).stdout).unwrap();
    assert_eq!(output.matches("drawn\tSRR").count(), 3, "{output}");
    let status = fixture.status();
    assert_eq!((&status["done"], &status["failed"]), (&3.into(), &0.into()));
    assert_eq!(status["draws"]["drawn"], 2);
    let reason = status["draws"]["failed"][run_name(1)].as_str().unwrap();
    assert!(reason.contains("cannot be used"), "{reason}");
    fs::write(&classes, whole).unwrap();
    // It is not tried again by itself.
    work();
    assert_eq!(fixture.status()["draws"]["drawn"], 2);
    success(&project, &["queue", "retry", fixture.queue()]);
    work();
    let status = fixture.status();
    assert_eq!(status["draws"]["drawn"], 3, "{status}");
    assert_eq!(status["draws"]["left"], 0);
}

/// The samples in the queue are those that `export --draws` makes of its counts.
fn assert_same_draws(fixture: &Fixture, runs: impl Iterator<Item = String>) {
    let [runs_directory, later] = [
        fixture.queue.join("runs"),
        fixture.root.path().join("again"),
    ];
    let [source, target] = [&runs_directory, &later].map(|path| path.to_str().unwrap());
    let arguments = [
        "export",
        "--draws",
        target,
        "--runs",
        source,
        "--bootstraps",
        "12",
    ];
    success(&fixture.project(), &arguments);
    for run in runs {
        let read = |directory: &Path| fs::read(directory.join(format!("{run}.h5"))).unwrap();
        assert!(read(&fixture.queue.join("draws")) == read(&later), "{run}");
    }
}

#[test]
fn workers_draw_before_too_many_counted_runs_lack_samples() {
    const RUNS: usize = 12;
    let fixture = Fixture::with_runs(RUNS);
    success(
        &fixture.project(),
        &["queue", "create", fixture.queue(), "--draws", "12"],
    );
    let names = |directory: &str, end: &str| {
        let files = fs::read_dir(fixture.queue.join(directory)).unwrap();
        let files = files.filter_map(|file| file.ok()?.file_name().into_string().ok());
        files.filter(|name| name.ends_with(end)).count()
    };
    let mut workers = [(); 2].map(|()| fixture.work(&["--max-undrawn", "2"]).spawn().unwrap());
    let (mut most, mut drew_early) = (0, false);
    while workers
        .iter_mut()
        .any(|worker| worker.try_wait().unwrap().is_none())
    {
        let drawn = names("draws", ".json");
        let done = names("records", ".done.json");
        most = most.max(done.saturating_sub(drawn));
        drew_early |= drawn > 0 && done < RUNS;
        std::thread::park_timeout(Duration::from_millis(50));
    }
    for worker in workers {
        finish(worker, &fixture);
    }
    let status = fixture.status();
    assert_eq!(status["done"], RUNS, "{status}\n{}", fixture.logs());
    assert_eq!(status["draws"]["drawn"], RUNS, "{status}");
    assert_eq!(names("draws", ".claim"), 0);
    assert!(
        drew_early,
        "all runs were counted first; {most} lacked samples"
    );
    assert_same_draws(&fixture, (0..RUNS).map(run_name));
}

#[test]
fn a_worker_that_ends_while_it_draws_leaves_the_run_to_others() {
    let fixture = Fixture::with_runs(1);
    let run = run_name(0);
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    let project = fixture.project();
    success(
        &project,
        &["queue", "create", fixture.queue(), "--draws", "1000"],
    );
    let draws = fixture.queue.join("draws");
    let names = || {
        let files = fs::read_dir(&draws).unwrap();
        let mut names: Vec<_> = files
            .map(|file| file.unwrap().file_name().into_string().unwrap())
            .collect();
        names.sort();
        names
    };
    // Left by a job that was killed as a whole.
    let stale = draws.join(format!(".rnaa-{run}.h5-abc"));
    let old = SystemTime::now() - Duration::from_secs(7200);
    fs::File::create(&stale).unwrap().set_modified(old).unwrap();

    let mut worker = Worker(fixture.work(&["--max-undrawn", "0"]).spawn().unwrap());
    let claim = format!("{run}.claim");
    until(Duration::from_secs(60), "a drawing", || {
        names().contains(&claim)
    });
    let terminated = Command::new("kill")
        .args(["-TERM", &worker.0.id().to_string()])
        .status();
    assert!(terminated.unwrap().success());
    worker.0.wait().unwrap();
    let left = names();
    let complete = [format!("{run}.h5"), format!("{run}.json")];
    // It may have been quick.
    let known = left
        .iter()
        .all(|name| complete.contains(name) || draws.join(name) == stale);
    assert!(known, "{left:?}");

    let next = ["queue", "draw", fixture.queue(), "--cpu-threads", "2"];
    success(&project, &next);
    assert_eq!(names(), complete);
}

#[test]
fn listed_and_counted_runs_can_go_without_samples() {
    let fixture = Fixture::with_runs(4);
    let project = fixture.project();
    let create = |options: &[&str]| {
        let arguments = [
            &["queue", "create", fixture.queue(), "--draws", "12"],
            options,
        ]
        .concat();
        command(&project, &arguments)
    };
    let list = fixture.root.path().join("elsewhere.txt");
    let except = ["--draws-except", list.to_str().unwrap()];
    fs::write(&list, "SRR1\n").unwrap();
    let refused = create(&except);
    let text = String::from_utf8_lossy(&refused.stderr).into_owned();
    assert!(
        !refused.status.success() && text.contains("no run of"),
        "{text}"
    );

    let text = format!("run_accession\tstudy\n{}\tA\n\nSRR1\tB\n", run_name(2));
    fs::write(&list, text).unwrap();
    assert!(create(&except).status.success());
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    let names = [0, 1, 3].map(run_name);
    let draws = |status: &Value| {
        ["drawn", "left", "left_out"].map(|name| status["draws"][name].as_u64().unwrap())
    };
    let status = fixture.status();
    assert_eq!(draws(&status), [3, 0, 1], "{status}\n{}", fixture.logs());
    assert!(
        !fixture
            .queue
            .join(format!("draws/{}.h5", run_name(2)))
            .exists()
    );
    assert_same_draws(&fixture, names.into_iter());

    // A queue without samples gets them for later runs. The option adds to the list.
    fs::remove_dir_all(fixture.queue.join("draws")).unwrap();
    let output = create(&["--draws-from-now"]);
    let text = String::from_utf8_lossy(&output.stdout).into_owned();
    assert!(text.contains("draws_left_out\t4"), "{text}");
    finish(
        fixture.work(&["--max-undrawn", "0"]).spawn().unwrap(),
        &fixture,
    );
    assert_eq!(draws(&fixture.status()), [0, 0, 4]);
}
