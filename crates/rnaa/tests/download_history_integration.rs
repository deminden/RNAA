//! Download history requires publisher identity or current strong origin evidence.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::committed_history;
use crate::support::commands;
use crate::support::download as download_support;
use crate::support::http::assert_complete_request;
use commands::command;
use download_support::{Server, body, choose, download, head, setup};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, RemoteFile,
    generations::{GenerationHead, OutputGroup},
};
use std::{fs, path::Path, sync::atomic::Ordering};

#[test]
fn normal_verification_backfills_sealed_download_digests() -> anyhow::Result<()> {
    let server = Server::new();
    let temp = tempfile::tempdir()?;
    let root = temp.path();
    let (_paths, db) = setup(root);
    let (_, head) = original(root, &server, &db, true);
    let catalog = rusqlite::Connection::open(db.path())?;
    catalog.execute(
        "DELETE FROM reference_index_digests WHERE generation_id=?1",
        [&head.generation_id],
    )?;
    let raw = raw_output(&db, &head);
    let cached = || digest_cached(&catalog, &head, &raw);
    commands::success(root, &["lineage", "--group", "download", "--verify"]);
    assert!(!cached()?);
    assert!(
        db.verified_generation_outputs(&head, &Fence::never())?
            .is_some()
    );
    if rnaa_storage::filesystem::type_name(Path::new(&raw.path)).as_deref() == Some("apfs") {
        assert!(cached()?);
    }
    Ok(())
}

fn raw_output(db: &Database, head: &GenerationHead) -> ManifestArtifact {
    db.generation_output_artifacts(head)
        .unwrap()
        .into_iter()
        .find(ManifestArtifact::is_raw_fastq)
        .expect("download has a raw FASTQ output")
}

fn digest_cached(
    catalog: &rusqlite::Connection,
    head: &GenerationHead,
    raw: &ManifestArtifact,
) -> rusqlite::Result<bool> {
    catalog.query_row(
        "SELECT EXISTS(SELECT 1 FROM reference_index_digests WHERE generation_id=?1 AND path=?2 AND sha256=?3)",
        rusqlite::params![head.generation_id, raw.path, raw.checksum],
        |row| row.get(0),
    )
}

#[test]
fn origin_waits_for_late_request_bytes_after_accepting_connection() {
    let (progress, received) = std::sync::mpsc::channel();
    let server = Server::with_request_progress(Some(progress));
    assert_complete_request(
        &server.base,
        "/a.fastq",
        received,
        || server.count("GET"),
        &body("a", "ACGT"),
    );
}
fn original(
    root: &Path,
    server: &Server,
    db: &Database,
    publisher: bool,
) -> (RemoteFile, GenerationHead) {
    let remote = server.remote(root, "/a.fastq", "reads.fastq", publisher);
    choose(db, vec![remote.clone()]);
    download(root);
    (remote, head(db))
}
fn switch(root: &Path, server: &Server, db: &Database, publisher: bool) -> GenerationHead {
    choose(
        db,
        vec![server.remote(root, "/b.fastq", "reads.fastq", publisher)],
    );
    download(root);
    head(db)
}
#[test]
fn checksum_history_reattaches_offline_without_changing_files_or_producer() {
    let server = Server::new();
    let (temp, _paths, db) = download_support::temporary_project();
    let root = temp.path();
    let (remote, first) = original(root, &server, &db, true);
    let payload_bytes = remote.bytes.unwrap();
    let raw = raw_output(&db, &first);
    let catalog = rusqlite::Connection::open(db.path()).unwrap();
    let cached = digest_cached(&catalog, &first, &raw).unwrap();
    let seal = first.payload_path.parent().unwrap().join("seal.json");
    let bytes = fs::read(&seal).unwrap();
    let second = switch(root, &server, &db, true);
    server.offline.store(true, Ordering::SeqCst);
    choose(&db, vec![remote]);
    let metrics = commands::success_metrics(root, &["download", "--concurrency", "1"]);
    assert_eq!(metrics.counters.md5_bytes, 0);
    assert_eq!(
        metrics.counters.digest_bytes_fastq,
        if cached { 0 } else { payload_bytes }
    );
    assert_eq!(head(&db), first);
    assert_eq!(server.count("GET"), 2);
    assert_eq!(server.count("HEAD"), 0);
    assert_eq!(fs::read(seal).unwrap(), bytes);
    assert!(db.verify_generation_head(&second).unwrap());
    assert_eq!(
        committed_history(&db, OutputGroup::Download, "RUN1").len(),
        2
    );
    let attempts = db.list_job_attempts(100).unwrap();
    assert_eq!(
        attempts
            .iter()
            .filter(|attempt| attempt.stage.as_str() == "download")
            .count(),
        3
    );
    assert!(attempts.iter().all(|attempt| attempt.state == "SUCCEEDED"));
}
#[test]
fn unchecksummed_history_requires_a_current_matching_strong_origin_validator() {
    let server = Server::new();
    let (temp, _paths, db) = download_support::temporary_project();
    let root = temp.path();
    let (remote, first) = original(root, &server, &db, false);
    switch(root, &server, &db, false);
    choose(&db, vec![remote]);
    download(root);
    assert_eq!(head(&db), first);
    assert_eq!(server.count("GET"), 2);
    assert_eq!(server.count("HEAD"), 1);
    let event = db
        .list_events(100)
        .unwrap()
        .into_iter()
        .find(|event| event.message == "download selected from verified history")
        .unwrap();
    assert_eq!(
        event.context["source_validations"][0]["kind"],
        "http_strong_etag"
    );
    assert_eq!(event.context["source_validations"][0]["status"], 304);
}
#[test]
fn changed_origin_or_unavailable_validation_does_not_reattach_old_bytes() {
    for variant in ["changed", "unversioned", "weak", "head_unsupported"] {
        let server = Server::new();
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let (paths, db) = setup(root);
        if variant == "unversioned" {
            server.origin("/a.fastq", body("a", "ACGT"), None, 200);
        }
        if variant == "weak" {
            server.origin("/a.fastq", body("a", "ACGT"), Some("W/\"a1\""), 200);
        }
        let (remote, first) = original(root, &server, &db, false);
        let second = switch(root, &server, &db, false);
        if variant == "changed" {
            server.origin("/a.fastq", body("c", "AAAA"), Some("\"a2\""), 200);
        }
        if variant == "head_unsupported" {
            server.head.store(false, Ordering::SeqCst);
        }
        choose(&db, vec![remote]);
        download(root);
        let current = head(&db);
        assert_ne!(current, first, "{variant}");
        assert_ne!(current, second);
        assert_eq!(server.count("GET"), 3, "{variant}");
        let expected = if variant == "changed" {
            body("c", "AAAA")
        } else {
            body("a", "ACGT")
        };
        assert_eq!(
            fs::read(
                current
                    .paths(&paths)
                    .unwrap()
                    .raw_run_dir("RUN1")
                    .join("reads.fastq")
            )
            .unwrap(),
            expected
        );
        assert!(db.verify_generation_head(&first).unwrap());
    }
}
#[test]
fn failed_origin_check_and_fetch_preserve_current_head_then_verified_retry_selects_history() {
    let server = Server::new();
    let (temp, _paths, db) = download_support::temporary_project();
    let root = temp.path();
    let (remote, first) = original(root, &server, &db, false);
    let second = switch(root, &server, &db, false);
    choose(&db, vec![remote]);
    server.offline.store(true, Ordering::SeqCst);
    assert!(
        !command(root, &["download", "--concurrency", "1"])
            .status
            .success()
    );
    assert_eq!(head(&db), second);
    assert!(db.verify_generation_head(&second).unwrap());
    server.offline.store(false, Ordering::SeqCst);
    download(root);
    assert_eq!(head(&db), first);
    assert_eq!(
        committed_history(&db, OutputGroup::Download, "RUN1").len(),
        2
    );
}
#[test]
fn corrupt_historical_payload_is_replaced_with_a_new_generation_and_preserved_for_diagnosis() {
    let server = Server::new();
    let (temp, paths, db) = download_support::temporary_project();
    let root = temp.path();
    let (remote, first) = original(root, &server, &db, true);
    let second = switch(root, &server, &db, true);
    let corrupt = first
        .paths(&paths)
        .unwrap()
        .raw_run_dir("RUN1")
        .join("reads.fastq");
    crate::support::shared_analysis::make_writable(&corrupt);
    fs::write(&corrupt, body("c", "AAAA")).unwrap();
    choose(&db, vec![remote]);
    download(root);
    let current = head(&db);
    assert_ne!(current, first);
    assert_ne!(current, second);
    assert_eq!(current.request_sha256, first.request_sha256);
    assert_eq!(fs::read(corrupt).unwrap(), body("c", "AAAA"));
    assert!(db.verify_generation_head(&current).unwrap());
    assert!(db.verify_generation_head(&second).unwrap());
}
#[test]
fn retry_of_multifile_transfer_revalidates_cached_unchecksummed_inputs() {
    for cache in ["current", "stale", "damaged"] {
        let server = Server::new();
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let (paths, db) = setup(root);
        server.origin("/b.fastq", body("b", "TGCA"), Some("\"b1\""), 503);
        choose(
            &db,
            vec![
                server.remote(root, "/a.fastq", "one.fastq", false),
                server.remote(root, "/b.fastq", "two.fastq", false),
            ],
        );
        assert!(
            !command(root, &["download", "--concurrency", "1"])
                .status
                .success()
        );
        assert_no_generation(&db, OutputGroup::Download, "RUN1");
        let expected = match cache {
            "stale" => {
                let updated = body("c", "AAAA");
                server.origin("/a.fastq", updated.clone(), Some("\"a2\""), 200);
                updated
            }
            "damaged" => {
                let digest = db
                    .latest_run_job("RUN1")
                    .unwrap()
                    .unwrap()
                    .request_sha256
                    .unwrap();
                let cached = paths
                    .download_transfer_dir("RUN1", &digest)
                    .join("raw")
                    .join("one.fastq")
                    .join("one.fastq");
                let original = body("a", "ACGT");
                assert_eq!(fs::read(&cached).unwrap(), original);
                let replacement = cached.with_added_extension("replacement");
                fs::write(&replacement, body("c", "AAAA")).unwrap();
                fs::rename(replacement, cached).unwrap();
                original
            }
            _ => body("a", "ACGT"),
        };
        server.origin("/b.fastq", body("b", "TGCA"), Some("\"b1\""), 200);
        download(root);
        let current = head(&db).paths(&paths).unwrap();
        assert_eq!(
            fs::read(current.raw_run_dir("RUN1").join("one.fastq")).unwrap(),
            expected,
            "{cache}"
        );
        assert_eq!(server.count("HEAD"), 1);
        assert_eq!(server.count("GET"), if cache == "current" { 3 } else { 4 });
    }
}
