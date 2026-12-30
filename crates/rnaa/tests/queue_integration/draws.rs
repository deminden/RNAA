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
    // A worker without runs to count draws them, and one that fails harms no other.
    let classes = fixture
        .queue
        .join("runs")
        .join(run_name(1))
        .join("classes.kec");
    let whole = fs::read(&classes).unwrap();
    fs::write(&classes, &whole[..whole.len() / 2]).unwrap();
    let output = work();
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
