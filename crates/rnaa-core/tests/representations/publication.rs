//! Storage tests use labelled controlled bytes, not a scientific/HDF5 oracle.
use super::{storage_support::*, support::*};
use anyhow::{Context, Result};
use rnaa_core::{Database, ProjectConfig};
use std::path::Path;

#[test]
fn published_bytes_survive_reopen_and_remain_separate_from_original_authority() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let original = frozen_science(&db, &head.generation_id)?;
    let receipt = fixture_candidate(
        &db,
        &head,
        b"Controlled storage fixture: not HDF5 and not a scientific fit",
    )?;
    let resources = resources(root.path())?;
    let session = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = session.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let published = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    let file = &published.conversion().derived;
    assert!(!Path::new(&file.path).starts_with(&head.payload_path));
    assert!(file.matches_file()?);
    assert!(receipt.source.matches_file()?);
    assert!(Path::new(&file.path).metadata()?.permissions().readonly());
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        assert_eq!(Path::new(&file.path).metadata()?.nlink(), 1);
        assert_ne!(
            Path::new(&file.path).metadata()?.ino(),
            Path::new(&receipt.derived.path).metadata()?.ino()
        );
    }
    assert_eq!(
        published
            .source()
            .producer_tool_versions()
            .get("rsdeseq2")
            .map(String::as_str),
        Some("0.4.0")
    );
    assert_eq!(frozen_science(&db, &head.generation_id)?, original);
    let again = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    assert_eq!(published, again);
    drop(source);
    drop(session);
    let reopened = Database::open(root.path())?;
    let session = super::support::session(&reopened, &resources)?;
    let source = session.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let view = source
        .published(published.operation_id(), &|| Ok(()))?
        .context("published view missing after reopen")?;
    assert_eq!(view.original(), &receipt.source);
    assert_eq!(view.physical(), file);
    view.verify(&|| Ok(()))?;
    drop(view);
    drop(source);
    drop(session);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    Ok(())
}
