//! Real download processes share capacity before HTTP and complete-copy publication.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::{committed_history, run_state};
use crate::support::commands;
use crate::support::download as download_support;
use crate::support::project::configure_project;
use crate::support::worker::assert_no_reservations;
use download_support::{DownloadProject, Server, choose, download, head, setup};
use rnaa_storage::{RunState, generations::OutputGroup, resources::ResourcePool};
use std::{fs, io::Write, path::Path, sync::atomic::Ordering};

use crate::support::worker::{
    block_single_cpu, cancel_waiting_peer, competing_project_roots, configure_resources,
    test_resources,
};
#[test]
fn competing_cli_waits_cancel_before_http_and_survivor_publishes_under_its_claim() {
    let origin = Server::new();
    let root = tempfile::tempdir().unwrap();
    let [a, b] = competing_project_roots(root.path());
    let (pa, da) = setup(&a);
    let (pb, db) = setup(&b);
    choose(
        &da,
        vec![origin.remote(&a, "/a.fastq", "reads.fastq", true)],
    );
    choose(
        &db,
        vec![origin.remote(&b, "/a.fastq", "reads.fastq", true)],
    );
    let pool_root = root.path().join("pool");
    let resources = test_resources(&pool_root, 1, 256, 15);
    let config = configure_resources(&pa, &da, resources.clone());
    configure_resources(&pb, &db, resources);
    let pool = ResourcePool::open(&pool_root).unwrap();
    let held = block_single_cpu(&pool, &config, root.path());
    let download_command = |root: &Path| {
        let mut command = commands::root_command(root);
        command.args(["download", "--concurrency", "1"]);
        command
    };
    cancel_waiting_peer(
        [
            (&a, &da, download_command(&a)),
            (&b, &db, download_command(&b)),
        ],
        "download",
        "waiting for shared resource capacity",
        &pool,
        held,
        || assert_eq!(origin.count("GET"), 0),
    );
    assert_eq!(origin.count("GET"), 1);
    assert_eq!(run_state(&db, "RUN1"), RunState::Verified);
    let current = head(&db);
    let current_paths = current.paths(&pb).unwrap();
    let manifest: serde_json::Value =
        crate::support::tables::read_json(current_paths.manifest_path("download", "RUN1"));
    assert_eq!(
        manifest["parameters"]["resource_execution"]["publication_reservation"]["owner"]["stage"],
        "download.publication"
    );
    assert_eq!(
        manifest["parameters"]["resource_execution"]["transfers"][0]["reservation"]["owner"]["stage"],
        "download.transfer"
    );
    let publication_disks = manifest["parameters"]["resource_execution"]["publication_reservation"]
        ["requested"]["disks"]
        .as_array()
        .unwrap();
    for path in [&pb.generations_dir, &pb.root] {
        let canonical = fs::canonicalize(path).unwrap();
        assert!(
            publication_disks
                .iter()
                .any(|d| d["path"].as_str() == canonical.to_str())
        );
    }
    assert!(db.verify_generation_head(&current).unwrap());
    assert_no_reservations(&pool);
}

#[test]
fn mixed_codecs_publish_with_a_large_configured_line_limit() {
    let project = DownloadProject::new();
    let DownloadProject {
        server: origin,
        paths,
        db,
        ..
    } = &project;
    let root = project.root();
    let pool_root = root.join("pool");
    configure_project(paths, db, |config| {
        config.resources = test_resources(&pool_root, 1, 112, 15);
        config.quant.fastq_max_line_mb = 64;
    });

    let plain = download_support::body("plain", "ACGT").repeat(64_000);
    let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    writer
        .write_all(&download_support::body("gzip", "TGCA").repeat(2000))
        .unwrap();
    let compressed = writer.finish().unwrap();
    origin.origin("/plain.fastq", plain.clone(), None, 200);
    origin.origin("/compressed.fastq", compressed.clone(), None, 200);
    choose(
        db,
        vec![
            origin.remote(root, "/plain.fastq", "plain.fastq", true),
            origin.remote(root, "/compressed.fastq", "compressed.fastq", true),
        ],
    );
    download(root);

    let generation = head(db);
    let current = generation.paths(paths).unwrap();
    let manifest: serde_json::Value =
        crate::support::tables::read_json(current.manifest_path("download", "RUN1"));
    let parameters = &manifest["parameters"];
    let counters = &parameters["execution_metrics"]["process_delta"]["counters"];
    assert_eq!(counters["fastq_decode_passes"], 2);
    let execution = &parameters["resource_execution"];
    assert_eq!(
        execution["publication_estimate"]["memory_bytes"],
        execution["publication_reservation"]["requested"]["memory_bytes"]
    );
    assert_eq!(origin.count("GET"), 2);
    let target = current.raw_run_dir("RUN1");
    assert_eq!(fs::read(target.join("plain.fastq")).unwrap(), plain);
    assert_eq!(
        fs::read(target.join("compressed.fastq")).unwrap(),
        compressed
    );
    assert!(db.verify_generation_head(&generation).unwrap());
    assert_no_reservations(&ResourcePool::open(&pool_root).unwrap());
}

#[test]
fn publication_capacity_failure_preserves_previous_head_and_cached_retry_avoids_refetch() {
    let project = DownloadProject::selected();
    let DownloadProject {
        server: origin,
        paths,
        db,
        ..
    } = &project;
    let root = project.root();
    let pool_root = root.join("pool");
    let configure =
        |memory| configure_resources(paths, db, test_resources(&pool_root, 1, memory, 15));
    configure(1);
    commands::failure(root, &["download", "--concurrency", "1"]);
    assert_eq!(origin.count("GET"), 0);
    assert_no_generation(db, OutputGroup::Download, "RUN1");
    configure(256);
    download(root);
    let first = head(db);
    choose(db, vec![project.source("/b.fastq", true)]);
    let config = configure(52);
    commands::failure(root, &["download", "--concurrency", "1"]);
    assert_eq!(head(db), first);
    assert!(db.verify_generation_head(&first).unwrap());
    assert_eq!(origin.count("GET"), 2);
    assert_eq!(
        committed_history(db, OutputGroup::Download, "RUN1").len(),
        1
    );
    let pool = ResourcePool::open(&pool_root).unwrap();
    assert_no_reservations(&pool);
    let run = db.get_run_for_ingest("RUN1").unwrap().unwrap();
    let request =
        rnaa_ingest::download::source_request_digest(&run, config.download.prefer).unwrap();
    let receipt_path = paths
        .download_transfer_dir("RUN1", &request)
        .join("raw/reads.fastq/reads.fastq.rnaa-verified.json");
    let receipt: serde_json::Value = crate::support::tables::read_json(&receipt_path);
    fs::write(&receipt_path, serde_json::to_vec(&receipt).unwrap()).unwrap();
    configure(256);
    download(root);
    let second = head(db);
    assert_ne!(first, second);
    let current = second.paths(paths).unwrap();
    let manifest: serde_json::Value =
        crate::support::tables::read_json(current.manifest_path("download", "RUN1"));
    assert_eq!(
        manifest["parameters"]["resource_execution"]["transfers"][0],
        receipt["resource_execution"]
    );
    assert_eq!(origin.count("GET"), 2);
    assert_no_reservations(&pool);
    let unavailable = root.join("not-a-directory");
    fs::write(&unavailable, b"held").unwrap();
    configure_resources(paths, db, test_resources(&unavailable, 1, 1, 15));
    origin.offline.store(true, Ordering::SeqCst);
    origin.head.store(false, Ordering::SeqCst);
    db.set_run_state("RUN1", RunState::Resolved, None).unwrap();
    download(root);
    assert_eq!(head(db), second);
    assert_eq!(origin.count("GET"), 2);
    assert_eq!(origin.count("HEAD"), 0);
}
