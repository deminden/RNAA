//! `rnaa run` stops where it is told to, and one failed run does not stop the others.
use super::local_fastq_integration::{empty, mates, project, results, transcripts};
use crate::support::commands::{command, success};
use rnaa_storage::{Database, state::RunState};
use std::{fs, path::Path};

/// Two local runs in a project without any sample metadata.
fn two_runs(root: &Path) {
    for run in ["RUN1", "RUN2"] {
        let files = ["R1", "R2"].map(|mate| root.join(format!("{run}_{mate}.fastq.gz")));
        for (file, bytes) in files.iter().zip(mates(&transcripts())) {
            fs::write(file, bytes).unwrap();
        }
        let [first, second] = files.each_ref().map(|file| file.to_str().unwrap());
        success(root, &["add", "--fastq", first, second, "--run", run]);
    }
}

fn state(db: &Database, run: &str) -> RunState {
    db.run_state(run).unwrap().unwrap()
}

#[test]
fn counts_need_no_design_and_equal_those_of_two_commands() {
    let (separate, separate_paths, separate_db) = project(empty);
    two_runs(separate.path());
    success(separate.path(), &["resolve"]);
    success(separate.path(), &["download"]);
    success(
        separate.path(),
        &["quant", "--strand", "auto", "--threads", "1"],
    );

    let (root, paths, db) = project(empty);
    let root = root.path();
    two_runs(root);
    let metrics = root.join("metrics.json");
    let options = [
        "run",
        "--until",
        "quant",
        "--strand",
        "auto",
        "--threads",
        "1",
        "--concurrency",
        "2",
        "--parts",
        "4",
        "--prefer",
        "sra",
        "--metrics-json",
        metrics.to_str().unwrap(),
    ];
    let output = command(root, &options);
    let text = String::from_utf8(output.stdout).unwrap();
    let errors = String::from_utf8(output.stderr).unwrap();
    assert_eq!(output.status.code(), Some(0), "{text}{errors}");
    assert!(text.contains("quant_completed\t2"), "{text}");
    assert!(text.contains("idle\tprocessors"), "{text}");
    assert!(!errors.contains("then fail"), "{errors}");
    assert!(
        errors.contains(r#"set quant.strand = "auto" in rnaa.toml"#),
        "{errors}"
    );
    let status = String::from_utf8(command(root, &["status"]).stdout).unwrap();
    assert!(
        status.contains("next\t`rnaa export --per-run DIR`"),
        "{status}"
    );
    assert!(!status.contains("RUN1"), "{status}");
    for run in ["RUN1", "RUN2"] {
        assert_eq!(state(&db, run), RunState::QuantDone);
        assert_eq!(
            results(&paths, &db, run),
            results(&separate_paths, &separate_db, run)
        );
    }
    let metrics: serde_json::Value = serde_json::from_slice(&fs::read(&metrics).unwrap()).unwrap();
    let used = &metrics["utilisation"];
    assert!(
        used["runs"]["RUN2"]["mapping"].as_f64().unwrap() > 0.0,
        "{used}"
    );
    assert!(
        used["processors"]["idle_share"].as_f64().unwrap() < 1.0,
        "{used}"
    );
    let settings = fs::read_to_string(&paths.config_path).unwrap();
    assert!(settings.contains("prefer = \"fastq\""), "{settings}");

    // The plan knows it, too, and changes nothing.
    let plan = command(root, &["run", "--dry-run"]);
    assert_eq!(plan.status.code(), Some(1));
    let text = String::from_utf8(plan.stdout).unwrap();
    assert!(
        text.contains("plan\truns\tok\t2 selected, 0 to download, 0 to count"),
        "{text}"
    );
    assert!(text.contains("plan\tdesign\tproblem\t"), "{text}");
    success(root, &["run", "--dry-run", "--until", "quant"]);

    // Again without work, and then one step too far.
    success(root, &["run", "--until", "quant"]);
    let output = command(root, &["run"]);
    assert_eq!(output.status.code(), Some(1));
    let errors = String::from_utf8(output.stderr).unwrap();
    assert!(
        errors.contains("nothing was downloaded or counted"),
        "{errors}"
    );
}

#[test]
fn download_alone_can_be_the_last_step() {
    let (root, paths, db) = project(empty);
    two_runs(root.path());
    success(root.path(), &["run", "--until", "download"]);
    assert_eq!(state(&db, "RUN1"), RunState::Verified);
    assert!(!paths.refs_dir.exists() || fs::read_dir(&paths.refs_dir).unwrap().next().is_none());
}

/// Several studies can share one long command: this is where the wrapper feeds it.
#[test]
fn runs_that_are_added_meanwhile_join_the_work() {
    let (root, _paths, db) = project(empty);
    let root = root.path();
    two_runs(root);
    let running = crate::support::commands::root_command(root)
        .args(["run", "--until", "quant", "--strand", "auto"])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    // The start of the command resolves the project itself.
    rnaa_runtime::test_wait::until(std::time::Duration::from_secs(60), "the first run", || {
        db.run_state("RUN1")
            .unwrap()
            .is_some_and(|state| state != RunState::Resolved)
    });
    let files = ["R1", "R2"].map(|mate| root.join(format!("RUN3_{mate}.fastq.gz")));
    for (file, bytes) in files.iter().zip(mates(&transcripts())) {
        fs::write(file, bytes).unwrap();
    }
    let [first, second] = files.each_ref().map(|file| file.to_str().unwrap());
    success(root, &["add", "--fastq", first, second, "--run", "RUN3"]);
    success(root, &["resolve"]);
    let output = running.wait_with_output().unwrap();
    let errors = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{errors}");
    for run in ["RUN1", "RUN2"] {
        assert_eq!(state(&db, run), RunState::QuantDone);
    }
    success(root, &["run", "--until", "quant", "--strand", "auto"]);
    assert_eq!(state(&db, "RUN3"), RunState::QuantDone);
}
