use serde_json::Value;
use std::{fs, path::Path};

use crate::support::commands::{assert_failure_condition, command as run, measured_command};
use rnaa_storage::error::Condition;

fn doctor(root: &Path, failure: Option<Condition>) -> Value {
    let temp = tempfile::tempdir().unwrap();
    let metrics = temp.path().join("doctor.json");
    let output = measured_command(root, &metrics)
        .args(["doctor", "--json"])
        .output()
        .unwrap();
    if let Some(failure) = failure {
        assert_failure_condition(output.status, &metrics, failure);
    } else {
        assert!(output.status.success(), "{output:?}");
    }
    serde_json::from_slice(&output.stdout).unwrap()
}

fn check<'a>(report: &'a Value, name: &str, status: &str) -> &'a Value {
    report["checks"]
        .as_array()
        .unwrap()
        .iter()
        .find(|check| check["name"] == name && check["status"] == status)
        .unwrap_or_else(|| panic!("missing {name} check with status {status}: {report}"))
}

#[test]
fn doctor_is_read_only_and_reports_project_errors_as_json() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path().join("not-yet-created");
    let report = doctor(&root, None);
    assert_eq!(report["checks"][0]["status"], "uninitialized");
    assert!(!root.exists(), "doctor must not initialize a project");

    assert!(run(&root, &["init"]).status.success());
    let before = fs::read(root.join("rnaa.toml")).unwrap();
    let report = doctor(&root, None);
    assert_eq!(report["ok"], true);
    assert!(report["project_id"].as_str().is_some());
    assert_eq!(
        report["engines"]["rsdeseq2"],
        rnaa_storage::engines::RSDESEQ2
    );
    assert_eq!(fs::read(root.join("rnaa.toml")).unwrap(), before);

    fs::remove_file(root.join("rnaa.toml")).unwrap();
    let report = doctor(&root, None);
    check(&report, "configuration", "ok");
    assert!(!root.join("rnaa.toml").exists());
    let db = rusqlite::Connection::open(root.join("state.sqlite")).unwrap();
    db.execute("UPDATE projects SET config_json = 'not-json'", [])
        .unwrap();
    drop(db);
    let report = doctor(&root, Some(Condition::InvalidConfiguration));
    check(&report, "configuration", "error");
    let db = rusqlite::Connection::open(root.join("state.sqlite")).unwrap();
    db.execute(
        "UPDATE projects SET config_json = ?1",
        [r#"{"project":{"name":"bad","schema_version":2}}"#],
    )
    .unwrap();
    drop(db);
    let report = doctor(&root, Some(Condition::InvalidConfiguration));
    check(&report, "configuration", "error");
    // A valid file takes precedence over a broken catalog copy, as in normal startup.
    fs::write(root.join("rnaa.toml"), &before).unwrap();
    assert!(run(&root, &["doctor", "--json"]).status.success());

    fs::write(root.join("rnaa.toml"), "not = [valid").unwrap();
    let report = doctor(&root, Some(Condition::InvalidConfiguration));
    assert_eq!(report["ok"], false);
    check(&report, "configuration", "error");
    crate::support::commands::fails_with_condition(
        &root,
        &["status"],
        Condition::InvalidConfiguration,
    );

    fs::write(root.join("rnaa.toml"), before).unwrap();
    fs::write(root.join("state.sqlite"), b"not a database").unwrap();
    let report = doctor(&root, Some(Condition::InvalidInput));
    check(&report, "catalog", "error");
}
