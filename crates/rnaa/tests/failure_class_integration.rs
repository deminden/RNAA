//! Failed runs tell a script whether repeating the command can help.
#![cfg(unix)]
use crate::support::commands::{command, json_output, success};
use crate::support::download::{self, Server};
use crate::support::project::{configure_project, temporary_project, write_reference_sources};
use crate::support::quant as quant_support;
use crate::support::{catalog::generation_head, tables::read_json};
use rnaa_storage::{RemoteFileKind, generations::OutputGroup};
use std::path::Path;

const NO_RETRY: i32 = 3;
const RETRY: i32 = 4;

#[track_caller]
fn assert_failure(root: &Path, args: &[&str], code: i32, class: &str, need: Option<(&str, &str)>) {
    // Repeating the command reports the same class.
    for _ in 0..2 {
        let output = command(root, args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(code), "{stderr}");
        assert!(stderr.contains(&format!("[{class}: ")), "{stderr}");
        let status = json_output(root, &["status", "--json"]);
        let failed = status["active_runs"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|run| run.get("failure_class").is_some())
            .collect::<Vec<_>>();
        assert_eq!(failed.len(), 1, "{status}");
        assert_eq!(failed[0]["failure_class"], class);
        for key in ["failure_setting", "failure_resource"] {
            let expected = need.filter(|(name, _)| *name == key).map(|(_, need)| need);
            assert_eq!(failed[0][key].as_str(), expected, "{}", failed[0]);
        }
    }
}

const QUANT: &[&str] = &["quant", "--worker-budget", "1"];

#[test]
fn malformed_reads_are_permanent() {
    let (root, _, _) = temporary_project(|root| quant_support::setup_runs(root, 2, true));
    assert_failure(root.path(), QUANT, NO_RETRY, "permanent_data", None);
}

#[test]
fn too_little_memory_needs_resources() {
    let (root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, 1, false));
    success(root.path(), &["refs", "prepare"]);
    quant_support::set_memory(&paths, &db, 70);
    let need = Some(("failure_resource", "memory"));
    assert_failure(root.path(), QUANT, RETRY, "needs_resources", need);
}

#[test]
fn a_missing_tool_needs_a_setting() {
    let (root, paths, db) = temporary_project(download::setup);
    let server = Server::new();
    server.origin("/RUN1.sra", b"archive".to_vec(), Some("\"v1\""), 200);
    let mut archive = server.remote(root.path(), "/RUN1.sra", "RUN1.sra", true);
    archive.kind = RemoteFileKind::Sra;
    download::choose(&db, vec![archive]);
    configure_project(&paths, &db, |config| {
        let sequence = "ACGTTGCA".repeat(40);
        let gtf = "chr1\tx\ttranscript\t1\t320\t.\t+\t.\tgene_id \"G\"; transcript_id \"tx\";\n";
        write_reference_sources(root.path(), config, &format!(">tx\n{sequence}\n"), gtf);
        config.extract.executable = "/no/such/xsra".into();
        config.resources.cpu_threads = 3;
    });
    let download = command(root.path(), &["download"]);
    assert!(download.status.success());
    // FASTQ is preferred by default. The output says why it is not used.
    let stderr = String::from_utf8_lossy(&download.stderr);
    assert!(
        stderr.contains("note: RUN1: using the SRA archive"),
        "{stderr}"
    );
    let manifest: serde_json::Value = read_json(
        generation_head(&db, OutputGroup::Download, "RUN1")
            .payload_path
            .join("manifests/download/RUN1.json"),
    );
    let source = &manifest["parameters"]["source"];
    assert_eq!(
        (&source["preferred"], &source["used"]),
        (&"fastq".into(), &"sra".into())
    );
    assert!(source["reason"].as_str().unwrap().contains("no FASTQ file"));
    let need = Some(("failure_setting", "extract.executable"));
    let quant = &["quant", "--worker-budget", "3"];
    assert_failure(root.path(), quant, NO_RETRY, "needs_setting", need);
}

#[test]
fn a_server_error_is_temporary() {
    let (root, paths, db) = temporary_project(download::setup);
    let server = Server::new();
    server.origin("/RUN1.fastq", b"reads".to_vec(), Some("\"v1\""), 500);
    let mut reads = server.remote(root.path(), "/RUN1.fastq", "RUN1.fastq", true);
    reads.kind = RemoteFileKind::Fastq;
    download::choose(&db, vec![reads]);
    configure_project(&paths, &db, |config| config.download.retries = 0);
    assert_failure(root.path(), &["download"], RETRY, "temporary", None);
}
