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
        let values = file.dataset(name).unwrap().read_f32().unwrap();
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
