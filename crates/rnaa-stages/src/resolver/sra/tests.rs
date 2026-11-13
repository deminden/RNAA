use super::*;
use serde_json::json;
use std::cell::Cell;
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
    use crate::download::ReqwestDownloader;
    let archive = parse(&descriptor())?.unwrap();
    let calls = Cell::new(0);
    let lookup = |_: &str| {
        calls.set(calls.get() + 1);
        Ok(Some(archive.clone()))
    };
    let mut runs = [run(LibraryLayout::Single)];
    let original = runs[0].remote_files.clone();
    extend(&mut runs, DownloadPreference::Fastq, &lookup, &|| Ok(()))?;
    assert_eq!(calls.get(), 0);
    assert_eq!(runs[0].remote_files, original);
    extend(&mut runs, DownloadPreference::Sra, &lookup, &|| Ok(()))?;
    assert_eq!(calls.get(), 1);
    assert!(ReqwestDownloader.sra_selected(&runs[0], DownloadPreference::Sra));
    extend(&mut runs, DownloadPreference::Sra, &lookup, &|| Ok(()))?;
    assert_eq!(calls.get(), 1);
    let mut paired = [run(LibraryLayout::Paired)];
    assert!(!ReqwestDownloader.fastq_recovery_available(&paired[0], DownloadPreference::Fastq));
    extend(&mut paired, DownloadPreference::Fastq, &lookup, &|| Ok(()))?;
    assert_eq!(calls.get(), 2);
    assert!(ReqwestDownloader.sra_selected(&paired[0], DownloadPreference::Fastq));
    Ok(())
}

#[test]
fn cancellation_after_discovery_cannot_attach_a_source() -> Result<()> {
    let cancelled = Cell::new(false);
    let mut runs = [run(LibraryLayout::Single)];
    let original = runs[0].remote_files.clone();
    let result = extend(
        &mut runs,
        DownloadPreference::Sra,
        &|_| {
            cancelled.set(true);
            parse(&descriptor())
        },
        &|| {
            if cancelled.get() {
                bail!("cancelled discovery")
            } else {
                Ok(())
            }
        },
    );
    assert!(format!("{:#}", result.unwrap_err()).contains("cancelled discovery"));
    assert_eq!(runs[0].remote_files, original);
    Ok(())
}

#[test]
fn insufficient_lookup_capacity_fails_before_network_and_releases_claims() -> Result<()> {
    use rnaa_core::resources::{ReservationOwner, ResourceConfig};
    let root = tempfile::tempdir()?;
    let resources = ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 32,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: fs::canonicalize(root.path())?,
            attempt_id: "resolver-attempt".into(),
            stage: "resolve".into(),
            run_accession: Some("SRR1".into()),
        },
    )?;
    let error = lookup(&Client::new(), &resources, "SRR1", &|| Ok(())).unwrap_err();
    assert!(format!("{error:#}").contains("discovery admission failed"));
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancelled_lookup_wait_retains_no_metadata_prefix_or_network_work() -> Result<()> {
    use rnaa_core::resources::{ReservationOwner, ResourceConfig};
    let root = tempfile::tempdir()?;
    let resources = ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 128,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: fs::canonicalize(root.path())?,
            attempt_id: "resolver-attempt".into(),
            stage: "resolve".into(),
            run_accession: Some("SRR1".into()),
        },
    )?;
    let blocker = resources.reserve(
        "other-worker",
        ResourceRequest {
            cpu_threads: 1,
            ..Default::default()
        },
        &|| Ok(()),
    )?;
    let checks = Cell::new(0);
    let error = lookup(&Client::new(), &resources, "SRR1", &|| {
        checks.set(checks.get() + 1);
        if checks.get() >= 3 {
            bail!("cancelled archive capacity wait");
        }
        Ok(())
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("cancelled archive capacity wait"));
    let waiting = resources.pool().snapshot()?;
    assert_eq!(waiting.reservations.len(), 1);
    assert_eq!(waiting.cpu_threads, 1);
    assert_eq!(waiting.memory_bytes, 0);
    drop(blocker);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
