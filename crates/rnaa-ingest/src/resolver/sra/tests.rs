use super::*;
use rnaa_storage::error::condition;
use serde_json::json;
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;
mod transport;

fn client() -> Client {
    crate::http::client().unwrap().build().unwrap()
}

fn descriptor() -> Value {
    json!({"version":"2","result":[{"bundle":"SRR1","status":200,"files":[{
        "accession":"SRR1","type":"sra","name":"SRR1","size":123,
        "md5":"d2c228a8b87c39dbc14a4a8840a23454",
        "locations":[{"service":"s3","region":"us-east-1","link":"https://archive.example/SRR1"}]
    }]}]})
}
fn parse(value: &Value) -> Result<Option<RemoteFile>> {
    response::parse(&serde_json::to_vec(value)?, "SRR1")
}
fn run(layout: LibraryLayout) -> RunRecord {
    parse_row_map(
        "project",
        serde_json::from_value(json!({
            "run_accession":"SRR1","study_accession":"SRP1",
            "library_layout":layout.as_str(),"fastq_ftp":"https://reads.example/SRR1_1.fastq.gz",
            "fastq_md5":"x","fastq_bytes":"123"
        }))
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn verified_public_archive_uses_publisher_bytes_and_deterministic_locations() -> Result<()> {
    let mut value = descriptor();
    let file = &mut value["result"][0]["files"][0];
    file["locations"]
        .as_array_mut()
        .unwrap()
        .push(json!({"link":"https://other.example/SRR1"}));
    let expected = parse(&value)?.unwrap();
    assert_eq!(expected.kind, RemoteFileKind::Sra);
    assert_eq!(expected.basename, "SRR1.sra");
    assert_eq!(expected.bytes, Some(123));
    assert_eq!(
        expected.md5.as_deref(),
        Some("d2c228a8b87c39dbc14a4a8840a23454")
    );
    value["result"][0]["files"][0]["locations"]
        .as_array_mut()
        .unwrap()
        .reverse();
    assert_eq!(parse(&value)?, Some(expected));
    assert!(parse(&json!([{"accession":"SRR1","status":404}]))?.is_none());
    assert!(parse(&json!([value["result"][0].clone()])).is_err());
    Ok(())
}

#[test]
fn corrupt_or_ambiguous_archive_descriptors_are_not_download_sources() {
    for (field, invalid) in [
        ("accession", json!("SRR2")),
        ("md5", json!("not-a-hash")),
        ("size", json!(0)),
        ("size", json!(u64::MAX)),
        ("noqual", json!("false")),
    ] {
        let mut value = descriptor();
        value["result"][0]["files"][0][field] = invalid.clone();
        assert!(parse(&value).is_err(), "archive {field}={invalid}");
    }
    let mut value = descriptor();
    value["version"] = json!("3");
    assert!(parse(&value).is_err(), "unsupported descriptor version");
    let mut value = descriptor();
    value["result"][0]["bundle"] = json!("SRR2");
    assert!(parse(&value).is_err(), "bundle belongs to a different run");
    let mut value = descriptor();
    let files = value["result"][0]["files"].as_array_mut().unwrap();
    let mut conflicting = files[0].clone();
    conflicting["md5"] = json!("00000000000000000000000000000000");
    files.push(conflicting);
    assert!(parse(&value).is_err(), "conflicting archive descriptors");
    let mut value = descriptor();
    let file = value["result"][0]["files"][0].as_object_mut().unwrap();
    assert!(file.remove("md5").is_some());
    assert!(parse(&value).is_err(), "missing publisher checksum");
}

#[test]
fn simplified_protected_paid_or_temporary_sources_are_not_full_public_archives() -> Result<()> {
    for (field, excluded) in [
        ("noqual", json!(true)),
        ("ceRequired", json!(true)),
        ("payRequired", json!(true)),
        ("name", json!("SRR1.sralite.1")),
        ("type", json!("vdbcache")),
        ("rehydrationRequired", json!(true)),
        ("encryptedForProjectId", json!(0)),
    ] {
        let mut value = descriptor();
        value["result"][0]["files"][0][field] = excluded.clone();
        assert!(parse(&value)?.is_none(), "archive {field}={excluded}");
    }
    for (field, excluded) in [
        ("ceRequired", json!(true)),
        ("payRequired", json!(true)),
        ("rehydrationRequired", json!(true)),
        ("encryptedForProjectId", json!(0)),
        ("region", json!("dbgap")),
        ("expirationDate", json!("2030-01-01")),
        ("link", json!("http://archive.example/SRR1")),
        ("link", json!("https://user:secret@archive.example/SRR1")),
        (
            "link",
            json!("https://archive.example/SRR1?token=temporary"),
        ),
    ] {
        let mut value = descriptor();
        value["result"][0]["files"][0]["locations"][0][field] = excluded.clone();
        assert!(parse(&value)?.is_none(), "location {field}={excluded}");
    }
    Ok(())
}

#[test]
fn discovery_preserves_complete_fastq_and_existing_archives_but_fills_missing_pairs() -> Result<()>
{
    use crate::download;
    let archive = parse(&descriptor())?.unwrap();
    let calls = Cell::new(0);
    let lookup = |_: &str| {
        calls.set(calls.get() + 1);
        Ok(Some(archive.clone()))
    };
    let mut runs = [run(LibraryLayout::Single)];
    let original = runs[0].remote_files.clone();
    extend(
        &mut runs,
        DownloadPreference::Fastq,
        &lookup,
        &Fence::never(),
    )?;
    assert_eq!(calls.get(), 0);
    assert_eq!(runs[0].remote_files, original);
    extend(&mut runs, DownloadPreference::Sra, &lookup, &Fence::never())?;
    assert_eq!(calls.get(), 1);
    assert!(download::sra_selected(&runs[0], DownloadPreference::Sra));
    extend(&mut runs, DownloadPreference::Sra, &lookup, &Fence::never())?;
    assert_eq!(calls.get(), 1);
    let mut paired = [run(LibraryLayout::Paired)];
    assert!(!download::fastq_recovery_available(
        &paired[0],
        DownloadPreference::Fastq
    ));
    extend(
        &mut paired,
        DownloadPreference::Fastq,
        &lookup,
        &Fence::never(),
    )?;
    assert_eq!(calls.get(), 2);
    assert!(download::sra_selected(
        &paired[0],
        DownloadPreference::Fastq
    ));
    Ok(())
}

#[test]
fn cancellation_after_discovery_cannot_attach_a_source() -> Result<()> {
    let cancelled = AtomicBool::new(false);
    let mut runs = [run(LibraryLayout::Single)];
    let original = runs[0].remote_files.clone();
    let result = extend(
        &mut runs,
        DownloadPreference::Sra,
        &|_: &str| {
            cancelled.store(true, Ordering::Relaxed);
            parse(&descriptor())
        },
        &Fence::with_interval(
            &|| {
                if cancelled.load(Ordering::Relaxed) {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            },
            Duration::ZERO,
        ),
    );
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    assert_eq!(runs[0].remote_files, original);
    Ok(())
}

fn lookup_resources(root: &std::path::Path, memory_mb: u64) -> Result<ExecutionResources> {
    use crate::test_resources;
    ExecutionResources::open(
        &test_resources::config(root, 1, memory_mb, 1),
        test_resources::owner(
            fs::canonicalize(root)?,
            "resolve.sra-source",
            "resolver-attempt",
            Some("SRR1"),
        ),
    )
}

#[test]
fn insufficient_lookup_capacity_fails_before_network_and_releases_claims() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = lookup_resources(root.path(), 32)?;
    let error = lookup(&client(), &resources, "SRR1", ENDPOINT, &Fence::never()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancelled_lookup_wait_retains_no_metadata_prefix_or_network_work() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = lookup_resources(root.path(), 128)?;
    // Reservations of one command do not wait for each other.
    let blocker =
        crate::test_resources::another_command(&resources, ResourceRequest::compute(1, 0))?;
    let cancel_at = Instant::now() + Duration::from_millis(75);
    let probe = || {
        if Instant::now() >= cancel_at {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = lookup(&client(), &resources, "SRR1", ENDPOINT, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    let waiting = resources.pool().snapshot()?;
    assert_eq!(waiting.reservations.len(), 1);
    assert_eq!(waiting.cpu_threads, 1);
    assert_eq!(waiting.memory_bytes, 0);
    drop(blocker);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
#[ignore = "run with bench/calibrate.py --archive-lookup"]
fn calibrate_archive_lookup() -> Result<()> {
    let root = std::env::var("RNAA_CALIBRATION_ROOT")?;
    let endpoint = std::env::var("RNAA_CALIBRATION_ENDPOINT")?;
    let resources = lookup_resources(root.as_ref(), 128)?;
    let client = crate::http::client()?.no_proxy().build()?;
    let actual = lookup(&client, &resources, "SRR1", &endpoint, &Fence::never())?;
    assert_eq!(
        actual,
        Some(RemoteFile {
            url: "https://archive.example/SRR1".into(),
            md5: Some("d2c228a8b87c39dbc14a4a8840a23454".into()),
            bytes: Some(123),
            kind: RemoteFileKind::Sra,
            basename: "SRR1.sra".into(),
            layout_change: None,
        })
    );
    Ok(())
}

#[test]
fn the_copy_on_aws_is_used_before_the_servers_of_ncbi() -> Result<()> {
    let mut value = descriptor();
    value["result"][0]["files"][0]["locations"] = json!([
        {"link":"https://sra-downloadb.be-md.ncbi.nlm.nih.gov/x/SRR1.1"},
        {"link":"https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR1/SRR1"},
    ]);
    let url = parse(&value)?.unwrap().url;
    assert_eq!(
        url,
        "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR1/SRR1"
    );
    Ok(())
}

#[test]
fn the_archive_of_another_run_is_a_problem_of_this_run_only() -> Result<()> {
    let mut value = descriptor();
    value["result"][0]["files"][0]["accession"] = json!("SRR0");
    let error = parse(&value).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    assert!(error.to_string().contains("SRR0"), "{error:#}");

    let mut runs = [run(LibraryLayout::Paired)];
    let lookup = |_: &str| parse(&value);
    let mut failures = extend(&mut runs, DownloadPreference::Sra, &lookup, &Fence::never())?;
    assert_eq!(failures.len(), 1);
    assert_eq!(
        runs[0].remote_files,
        run(LibraryLayout::Paired).remote_files
    );

    // The project already has an archive of it, so a failed lookup changes nothing.
    let mut stored = run(LibraryLayout::Paired);
    stored.remote_files.push(parse(&descriptor())?.unwrap());
    let known = |_: &str| Ok(Some((stored.clone(), true)));
    keep_archives(&mut runs, &mut failures, known)?;
    assert!(failures.is_empty());
    assert_eq!(runs[0].remote_files, stored.remote_files);

    // A new address of the same file does not change a finished download.
    runs[0].remote_files.last_mut().unwrap().url = "https://new.example/SRR1".into();
    let moved = runs[0].clone();
    keep_archives(&mut runs, &mut failures, known)?;
    assert_eq!(runs[0].remote_files, stored.remote_files);
    let mut runs = [moved.clone()];
    keep_archives(&mut runs, &mut failures, |_: &str| {
        Ok(Some((stored.clone(), false)))
    })?;
    assert_eq!(runs[0].remote_files, moved.remote_files);
    Ok(())
}
