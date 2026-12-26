use rnaa_storage::error::Condition;
use std::{
    ffi::OsStr,
    path::{Path, PathBuf},
    process::{Command, ExitStatus, Output},
};

pub const EXPORT_CURRENT_CORRELATION: &[&str] =
    &["export", "--what", "correlation", "--require-current"];

pub fn root_command(root: impl AsRef<OsStr>) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_rnaa"));
    command.arg("--root").arg(root);
    command
}

pub fn command(root: &Path, args: &[&str]) -> Output {
    root_command(root).args(args).output().unwrap()
}

pub fn measured_command(root: &Path, metrics: &Path) -> Command {
    let mut command = root_command(root);
    command.arg("--metrics-json").arg(metrics);
    command
}

#[track_caller]
pub fn success(root: &Path, args: &[&str]) {
    checked_output(root, args);
}

#[track_caller]
pub fn success_metrics(root: &Path, args: &[&str]) -> rnaa_runtime::metrics::Snapshot {
    #[derive(serde::Deserialize)]
    struct Report {
        succeeded: bool,
        metrics: rnaa_runtime::metrics::Snapshot,
    }
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("metrics.json");
    let mut measured = vec!["--metrics-json", path.to_str().unwrap()];
    measured.extend_from_slice(args);
    success(root, &measured);
    let report: Report = super::tables::read_json(path);
    assert!(report.succeeded, "{args:?} reported unsuccessful execution");
    report.metrics
}

#[track_caller]
pub fn failure(root: &Path, args: &[&str]) {
    let output = command(root, args);
    assert!(!output.status.success(), "{args:?} unexpectedly succeeded");
}

#[track_caller]
pub fn fails_with_condition(root: &Path, args: &[&str], expected: Condition) {
    let temp = tempfile::tempdir().unwrap();
    let metrics = temp.path().join("metrics.json");
    let output = measured_command(root, &metrics)
        .args(args)
        .output()
        .unwrap();
    assert!(
        metrics.exists(),
        "{args:?} did not record metrics: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_failure_condition(output.status, &metrics, expected);
}

#[track_caller]
pub fn assert_failure_condition(status: ExitStatus, metrics: &Path, expected: Condition) {
    // Failed runs have exit codes of their own.
    assert!(matches!(status.code(), Some(1 | 3 | 4)), "{status}");
    let report: serde_json::Value = super::tables::read_json(metrics);
    assert_eq!(report["succeeded"], false);
    let actual: Option<Condition> =
        serde_json::from_value(report["error_condition"].clone()).unwrap();
    assert_eq!(actual, Some(expected), "{report}");
}

#[track_caller]
pub fn json_output(root: &Path, args: &[&str]) -> serde_json::Value {
    let output = checked_output(root, args);
    serde_json::from_slice(&output.stdout)
        .unwrap_or_else(|error| panic!("{args:?} returned invalid JSON: {error}"))
}

#[track_caller]
pub fn unpublished_gc(root: &Path, args: &[&str]) -> serde_json::Value {
    json_output(
        root,
        &[&["storage", "generations", "unpublished", "gc"][..], args].concat(),
    )
}

#[track_caller]
pub fn clean_inputs(root: &Path, mode: &str, args: &[&str]) -> serde_json::Value {
    json_output(
        root,
        &[&["storage", "files", "clean", "--mode", mode][..], args].concat(),
    )
}

#[track_caller]
pub fn trash_inputs_now(root: &Path, mode: &str) -> serde_json::Value {
    clean_inputs(root, mode, &["--apply", "--trash-days", "0"])
}

#[track_caller]
pub fn purge_expired_files(root: &Path, expected: usize) {
    let purged = json_output(
        root,
        &["storage", "files", "gc", "--apply", "--purge-expired"],
    );
    assert!(purged["errors"].as_array().unwrap().is_empty());
    let entries = purged["entries"].as_array().unwrap();
    assert_eq!(
        entries
            .iter()
            .filter(|entry| entry["state"] == "PURGED")
            .count(),
        expected
    );
}

#[track_caller]
pub fn checked_output(root: &Path, args: &[&str]) -> Output {
    let result = command(root, args);
    let detail = if result.status.success() {
        String::new()
    } else {
        use std::io::{Read, Seek, SeekFrom};
        let mut tail = Vec::new();
        if let Ok(mut file) = std::fs::File::open(
            root.join("logs")
                .join(format!("{}.log", args.first().unwrap_or(&"rnaa"))),
        ) {
            if let Ok(meta) = file.metadata() {
                let _ = file.seek(SeekFrom::Start(meta.len().saturating_sub(65536)));
            }
            let _ = file.take(65536).read_to_end(&mut tail);
        }
        String::from_utf8_lossy(&tail).into_owned()
    };
    assert!(
        result.status.success(),
        "{args:?} exited with {}\n{}\n{}\n{detail}",
        result.status,
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

#[track_caller]
pub fn printed_directory(root: &Path, args: &[&str], label: &str) -> PathBuf {
    let output = checked_output(root, args);
    let stdout = String::from_utf8(output.stdout).unwrap();
    let prefix = format!("{label}\t");
    let path = stdout
        .lines()
        .find_map(|line| line.strip_prefix(&prefix))
        .unwrap_or_else(|| panic!("{args:?} did not print a {label} directory: {stdout}"));
    PathBuf::from(path)
}

pub fn quant_lineage_args<'a>(run: &'a str, options: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec!["lineage", "--group", "quant", "--subject", run];
    args.extend_from_slice(options);
    args
}

pub const fn condition_contrast<'a>(
    design: &'a str,
    numerator: &'a str,
    denominator: &'a str,
) -> [&'a str; 7] {
    [
        "deseq2",
        "--design",
        design,
        "--contrast",
        "condition",
        numerator,
        denominator,
    ]
}

pub fn corr_with_default_genes<'a>(model: &'a str, out: &'a str) -> [&'a str; 7] {
    [
        "corr",
        "--adjust",
        "residualize",
        "--model",
        model,
        "--out",
        out,
    ]
}

/// Unadjusted correlation of a gene set into the given output.
pub fn corr_unadjusted<'a>(geneset: &'a str, out: &'a str) -> [&'a str; 7] {
    [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        geneset,
        "--out",
        out,
    ]
}

/// Residualize against the specified sample design before correlation.
pub fn corr_residualized<'a>(model: &'a str, geneset: &'a str, out: &'a str) -> [&'a str; 9] {
    [
        "corr",
        "--adjust",
        "residualize",
        "--model",
        model,
        "--geneset",
        geneset,
        "--out",
        out,
    ]
}

pub fn module_options(gmt: &Path) -> [&str; 6] {
    [
        "--module-gmt",
        gmt.to_str().unwrap(),
        "--module-min-size",
        "2",
        "--fgsea-permutations",
        "100",
    ]
}

/// Use an explicit matrix as the source for a correlation request.
pub fn corr_on_matrix<'a>(
    matrix: &'a Path,
    args: impl IntoIterator<Item = &'a str>,
) -> Vec<&'a str> {
    ["corr", "--matrix", matrix.to_str().unwrap()]
        .into_iter()
        .chain(args.into_iter().skip(1))
        .collect()
}
