use super::*;
use rnaa_storage::error::condition;
use serde_json::json;
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;
mod transport;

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
    for case in [
        "version",
        "bundle",
        "file-run",
        "md5",
        "missing-md5",
        "zero",
        "overflow",
        "ambiguous",
        "flag",
    ] {
        let mut value = descriptor();
        match case {
            "version" => value["version"] = json!("3"),
            "bundle" => value["result"][0]["bundle"] = json!("SRR2"),
            "file-run" => value["result"][0]["files"][0]["accession"] = json!("SRR2"),
            "md5" => value["result"][0]["files"][0]["md5"] = json!("not-a-hash"),
            "missing-md5" => value["result"][0]["files"][0]
                .as_object_mut()
                .unwrap()
                .remove("md5")
                .map(|_| ())
                .unwrap(),
            "zero" => value["result"][0]["files"][0]["size"] = json!(0),
            "overflow" => value["result"][0]["files"][0]["size"] = json!(u64::MAX),
            "ambiguous" => {
                let mut different = value["result"][0]["files"][0].clone();
                different["md5"] = json!("00000000000000000000000000000000");
                value["result"][0]["files"]
                    .as_array_mut()
                    .unwrap()
                    .push(different);
            }
            "flag" => value["result"][0]["files"][0]["noqual"] = json!("false"),
            _ => unreachable!(),
        }
        assert!(parse(&value).is_err(), "{case}");
    }
}

#[test]
fn simplified_protected_paid_or_temporary_sources_are_not_full_public_archives() -> Result<()> {
    for case in [
        "noqual",
        "file-ce",
        "file-paid",
        "lite-name",
        "cache",
        "rehydrate",
        "file-encrypted",
        "ce",
        "paid",
        "location-rehydrate",
        "location-encrypted",
        "dbgap",
        "expiration",
        "http",
        "credentials",
        "query",
    ] {
        let mut value = descriptor();
        let file = &mut value["result"][0]["files"][0];
        match case {
            "noqual" => file["noqual"] = json!(true),
            "file-ce" => file["ceRequired"] = json!(true),
            "file-paid" => file["payRequired"] = json!(true),
            "lite-name" => file["name"] = json!("SRR1.sralite.1"),
            "cache" => file["type"] = json!("vdbcache"),
            "rehydrate" => file["rehydrationRequired"] = json!(true),
            "file-encrypted" => file["encryptedForProjectId"] = json!(0),
            "ce" => file["locations"][0]["ceRequired"] = json!(true),
            "paid" => file["locations"][0]["payRequired"] = json!(true),
            "location-rehydrate" => file["locations"][0]["rehydrationRequired"] = json!(true),
            "location-encrypted" => file["locations"][0]["encryptedForProjectId"] = json!(0),
            "dbgap" => file["locations"][0]["region"] = json!("dbgap"),
            "expiration" => file["locations"][0]["expirationDate"] = json!("2030-01-01"),
            "http" => file["locations"][0]["link"] = json!("http://archive.example/SRR1"),
            "credentials" => {
                file["locations"][0]["link"] = json!("https://user:secret@archive.example/SRR1")
            }
            "query" => {
                file["locations"][0]["link"] = json!("https://archive.example/SRR1?token=temporary")
            }
            _ => unreachable!(),
        }
        assert!(parse(&value)?.is_none(), "{case}");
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
        &|_| {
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
    let error = lookup(
        &Client::new(),
        &resources,
        "SRR1",
        ENDPOINT,
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancelled_lookup_wait_retains_no_metadata_prefix_or_network_work() -> Result<()> {
    let root = tempfile::tempdir()?;
    let resources = lookup_resources(root.path(), 128)?;
    let blocker = resources.reserve(
        "other-worker",
        ResourceRequest::compute(1, 0),
        &rnaa_storage::Fence::never(),
    )?;
    let cancel_at = Instant::now() + Duration::from_millis(75);
    let probe = || {
        if Instant::now() >= cancel_at {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = lookup(&Client::new(), &resources, "SRR1", ENDPOINT, &fence).unwrap_err();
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
    let client = Client::builder().no_proxy().build()?;
    let actual = lookup(&client, &resources, "SRR1", &endpoint, &Fence::never())?;
    assert_eq!(
        actual,
        Some(RemoteFile {
            url: "https://archive.example/SRR1".into(),
            md5: Some("d2c228a8b87c39dbc14a4a8840a23454".into()),
            bytes: Some(123),
            kind: RemoteFileKind::Sra,
            basename: "SRR1.sra".into(),
        })
    );
    Ok(())
}
