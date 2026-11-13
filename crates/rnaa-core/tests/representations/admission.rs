//! Storage tests use labelled controlled bytes, not a scientific/HDF5 oracle.
use super::{storage_support::*, support::*};
use anyhow::{Context, Result, bail};
use rnaa_core::{Database, ProjectConfig, generations::GenerationGcOptions};
use std::path::Path;

#[test]
fn pending_intent_protects_its_source_and_capacity_refusal_writes_no_intent() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled pending publication fixture")?;
    let resources = resources(root.path())?;
    let s = super::support::session(&db, &resources)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    assert!(
        publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(())
        )
        .is_err()
    );
    let conn = rusqlite::Connection::open(db.path())?;
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM generation_representations", [], |r| r
            .get::<_, i64>(0))?,
        0
    );
    drop(source);
    drop(s);
    let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    assert!(publish_fixture(&source, &receipt,codec_request(),receipt.derived.bytes,&|| {
        if conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_representations WHERE state='PREPARED')",[],|r|r.get::<_,bool>(0))? {bail!("controlled interruption immediately after intent");}Ok(())
    }).is_err());
    drop(source);
    drop(s);
    publish(&db)?;
    let report = db.generation_gc(GenerationGcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    let entry = report
        .entries
        .iter()
        .find(|e| e.generation_id == head.generation_id)
        .context("pending source omitted from GC")?;
    assert!(
        entry
            .reasons
            .iter()
            .any(|r| r == "pending_representation_publication")
    );
    assert!(head.payload_path.is_dir());
    assert!(receipt.source.matches_file()?);
    Ok(())
}

#[test]
fn simultaneous_publication_destinations_cannot_borrow_each_others_disk_promises() -> Result<()> {
    use rnaa_core::resources::{DiskRequest, ResourceRequest};
    use std::{fs, sync::Arc};
    const MIB: u64 = 1024 * 1024;
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled disk-admission fixture")?;
    let resources = resources(root.path())?;
    let a = root.path().join("staging-a");
    let b = root.path().join("staging-b");
    fs::create_dir(&a)?;
    fs::create_dir(&b)?;
    let codec = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 64 * 1024,
        disks: vec![
            DiskRequest {
                path: a.clone(),
                bytes: 8 * MIB,
            },
            DiskRequest {
                path: b.clone(),
                bytes: 8 * MIB,
            },
        ],
    };
    for (disks, accepted) in [
        (
            vec![DiskRequest {
                path: root.path().into(),
                bytes: 32 * MIB,
            }],
            false,
        ),
        (
            vec![
                DiskRequest {
                    path: root.path().into(),
                    bytes: 24 * MIB,
                },
                DiskRequest {
                    path: a.clone(),
                    bytes: 16 * MIB,
                },
            ],
            false,
        ),
        (
            vec![
                DiskRequest {
                    path: root.path().into(),
                    bytes: 24 * MIB + 64 * 1024,
                },
                DiskRequest {
                    path: a.clone(),
                    bytes: 8 * MIB,
                },
                DiskRequest {
                    path: b.clone(),
                    bytes: 8 * MIB,
                },
            ],
            true,
        ),
    ] {
        let metadata = db.representation_metadata_plan()?;
        let mut complete = metadata.with_publication_work(
            codec.clone(),
            root.path(),
            head.payload_path.parent().unwrap(),
            8 * MIB,
        )?;
        complete.disks = disks;
        let work = resources.reserve("publication-destination-test", complete, &|| Ok(()))?;
        let s = db
            .representation_session(metadata, Arc::new(work))?
            .context("unexpected busy test project")?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        let result = publish_fixture(&source, &receipt, codec.clone(), 8 * MIB, &|| Ok(()));
        if accepted {
            assert!(result?.conversion().derived.matches_file()?);
        } else {
            let error = result
                .err()
                .context("insufficient publication destinations were accepted")?;
            assert!(error.to_string().contains("disk promises"), "{error:#}");
            let count: i64 = rusqlite::Connection::open(db.path())?.query_row(
                "SELECT COUNT(*) FROM generation_representations",
                [],
                |r| r.get(0),
            )?;
            assert_eq!(count, 0);
            assert!(receipt.source.matches_file()?);
        }
    }
    Ok(())
}

#[test]
fn unindexed_operation_directories_are_preserved_even_when_empty() -> Result<()> {
    use std::fs;
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled unindexed directory fixture")?;
    let resources = resources(root.path())?;
    let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let conn = rusqlite::Connection::open(db.path())?;
    assert!(publish_fixture(&source, &receipt,codec_request(),receipt.derived.bytes,&|| {
        if conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_representations WHERE state='PREPARED')",[],|r|r.get::<_,bool>(0))? {bail!("controlled pre-directory interruption");}Ok(())
    }).is_err());
    let operation: String = conn.query_row(
        "SELECT operation_id FROM generation_representations",
        [],
        |r| r.get(0),
    )?;
    let dir = head
        .payload_path
        .parent()
        .unwrap()
        .join("representations")
        .join(operation);
    fs::create_dir_all(&dir)?;
    assert!(
        publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(())
        )
        .is_err()
    );
    assert!(dir.is_dir());
    assert!(fs::read_dir(dir)?.next().is_none());
    assert!(receipt.source.matches_file()?);
    Ok(())
}

#[test]
fn a_live_codec_cannot_publish_under_a_different_allowance() -> Result<()> {
    use rnaa_core::generations::representations::{ConversionReceipt, VerifiedRepresentation};
    use rnaa_core::resources::{ResourceRequest, ResourceReservation};
    use std::cell::Cell;
    struct WrongOwner<'a> {
        receipt: &'a ConversionReceipt,
        work: &'a ResourceReservation,
        called: Cell<bool>,
    }
    impl VerifiedRepresentation for WrongOwner<'_> {
        fn receipt(&self) -> &ConversionReceipt {
            self.receipt
        }
        fn work(&self) -> &ResourceReservation {
            self.work
        }
        fn request(&self) -> ResourceRequest {
            codec_request()
        }
        fn maximum_output_bytes(&self) -> u64 {
            self.receipt.derived.bytes
        }
        fn reauthenticate(&self, _: &dyn Fn() -> Result<()>) -> Result<()> {
            self.called.set(true);
            bail!("wrong claim must be rejected before codec use")
        }
    }
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled cross-allowance fixture")?;
    let resources = resources(root.path())?;
    let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let other = resources.reserve(
        "other-control",
        ResourceRequest {
            cpu_threads: 0,
            memory_bytes: 64 * 1024,
            disks: vec![],
        },
        &|| Ok(()),
    )?;
    let codec = WrongOwner {
        receipt: &receipt,
        work: &other,
        called: Cell::new(false),
    };
    let error = source
        .publish_verified(&codec, &|| Ok(()))
        .err()
        .context("another claim was accepted")?;
    assert!(
        error.to_string().contains("same complete allowance"),
        "{error:#}"
    );
    assert!(!codec.called.get());
    let count: i64 = rusqlite::Connection::open(db.path())?.query_row(
        "SELECT COUNT(*) FROM generation_representations",
        [],
        |r| r.get(0),
    )?;
    assert_eq!(count, 0);
    assert!(receipt.source.matches_file()?);
    Ok(())
}
