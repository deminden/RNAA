//! Real command boundaries over a controlled sealed historical producer. These
//! fixtures exercise storage authority, not biological engine parity.
#[path = "format_migration/encoders.rs"]
mod encoders;
#[path = "format_migration/locations.rs"]
mod locations;
#[path = "../../rnaa-core/tests/representations/support.rs"]
mod producer;
#[path = "format_migration/scratch.rs"]
mod scratch;
#[path = "format_migration/scratch_wait.rs"]
mod scratch_wait;
#[path = "format_migration/settings.rs"]
mod settings;
#[path = "format_migration/waits.rs"]
mod waits;
use anyhow::{Context, Result};
use rnaa_core::{Database, ProjectConfig, ProjectPaths, generations::GenerationHead};
use rusqlite::Connection;
use serde_json::Value;
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn command(root: &Path, args: &[&str]) -> Result<Output> {
    Ok(Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .arg("storage")
        .arg("migrate-formats")
        .args(args)
        .output()?)
}
fn report(root: &Path, args: &[&str]) -> Result<Value> {
    let out = command(root, args)?;
    anyhow::ensure!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(serde_json::from_slice(&out.stdout)?)
}
struct Fixture {
    root: tempfile::TempDir,
    db: Database,
    head: GenerationHead,
}
fn fixture(legacy: bool) -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.cpu_threads = 2;
    config.resources.memory_mb = 1024;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 30;
    let db = Database::create(root.path(), &config)?;
    config.save(&ProjectPaths::new(root.path()).config_path)?;
    let head = producer::publish(&db)?;
    if legacy {
        let conn = Connection::open(db.path())?;
        conn.execute_batch(
            "DROP TRIGGER shared_representation_blocks_retirement_insert;
            DROP TRIGGER shared_representation_blocks_retirement_update;
            DROP TRIGGER shared_representation_requires_live_generation;
            DROP TRIGGER shared_representation_state_is_monotonic;
            DROP TABLE generation_shared_representations;
            DROP TABLE generation_representations;
            DROP TABLE generation_shared_views;
            ALTER TABLE generation_retirements DROP COLUMN representations_json;
            DELETE FROM schema_migrations WHERE version > '0022_export_recovery';",
        )?;
        // A generic Database::open would backfill this original metadata. The
        // format command must only install its three operational schemas.
        conn.execute("INSERT INTO runs(project_id,study_accession,run_accession,library_layout,urls_json,md5_json,bytes_json,remote_files_json,metadata_json,state,updated_at) VALUES(?1,'study','RUN1','SINGLE','[]','[]','[]','[]','{\"condition\":\"DMSO\"}','VERIFIED','fixture')",[db.project_id()])?;
        conn.pragma_update(None, "journal_mode", "DELETE")?;
    }
    Ok(Fixture { root, db, head })
}
fn conversions(value: &Value) -> Vec<&Value> {
    value["entries"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|v| v["skip_reason"].is_null())
        .collect()
}
fn local_rows(db: &Database) -> Result<Vec<(String, String, String)>> {
    let conn = Connection::open(db.path())?;
    Ok(conn.prepare("SELECT operation_id,descriptor_sha256,file_identity_json FROM generation_representations ORDER BY operation_id")?
        .query_map([], |r| Ok((r.get(0)?,r.get(1)?,r.get(2)?)))?.collect::<rusqlite::Result<_>>()?)
}

#[test]
fn preview_authenticates_legacy_sources_without_upgrading_or_creating_a_store() -> Result<()> {
    let f = fixture(true)?;
    let before = fs::read(f.db.path())?;
    let shared = f.root.path().join("missing-shared");
    let value = report(f.root.path(), &["--shared-root", shared.to_str().unwrap()])?;
    assert_eq!(value["complete"], true);
    assert_eq!(conversions(&value).len(), 2);
    for entry in conversions(&value) {
        assert_eq!(entry["status"], "would_convert");
        assert_eq!(entry["conversion"]["rows"], 1);
    }
    assert_eq!(value["entries"].as_array().unwrap().len(), 4);
    assert!(
        value["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v["skip_reason"] == "sealed_unregistered_file_requires_separate_authority")
    );
    assert_eq!(fs::read(f.db.path())?, before);
    assert!(!shared.exists());
    assert!(
        !f.head
            .payload_path
            .parent()
            .unwrap()
            .join("representations")
            .exists()
    );
    assert_eq!(
        Connection::open(f.db.path())?.query_row(
            "SELECT COUNT(*) FROM schema_migrations",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        22
    );
    assert_eq!(
        producer::resources(f.root.path())?
            .pool()
            .snapshot()?
            .memory_bytes,
        0
    );
    Ok(())
}

#[test]
fn apply_upgrades_only_operational_catalogs_and_reuses_verified_conversion_identity() -> Result<()>
{
    let f = fixture(true)?;
    let first = report(f.root.path(), &["--apply"])?;
    for entry in conversions(&first) {
        assert_eq!(entry["status"], "converted");
    }
    let identities = local_rows(&f.db)?;
    assert_eq!(identities.len(), 2);
    let second = report(f.root.path(), &["--apply"])?;
    for entry in conversions(&second) {
        assert_eq!(entry["status"], "reused");
    }
    assert_eq!(local_rows(&f.db)?, identities);
    let conn = Connection::open(f.db.path())?;
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM schema_migrations", [], |r| r
            .get::<_, i64>(0))?,
        25
    );
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM run_metadata", [], |r| r
            .get::<_, i64>(0))?,
        0
    );
    assert_eq!(
        conn.query_row(
            "SELECT metadata_json FROM runs WHERE run_accession='RUN1'",
            [],
            |r| r.get::<_, String>(0)
        )?,
        "{\"condition\":\"DMSO\"}"
    );
    let resources = producer::resources(f.root.path())?;
    let session = producer::session(&f.db, &resources)?;
    for entry in conversions(&second) {
        let source = session.source(
            &f.head.generation_id,
            Path::new(entry["original"]["path"].as_str().unwrap()),
            &|| Ok(()),
        )?;
        assert_eq!(source.proof().producer_tool_versions()["rsdeseq2"], "0.4.0");
        let view = source
            .published(
                entry["operation_id"]
                    .as_str()
                    .context("operation missing")?,
                &|| Ok(()),
            )?
            .context("representation missing")?;
        view.verify(&|| Ok(()))?;
        assert!(view.original().matches_file()?);
    }
    drop(session);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    assert!(f.db.verify_generation_head(&f.head)?);
    Ok(())
}

#[test]
fn apply_shares_real_hdf5_and_repeated_preview_and_apply_preserve_authority() -> Result<()> {
    let f = fixture(false)?;
    let shared = f.root.path().join("shared");
    let args = ["--apply", "--shared-root", shared.to_str().unwrap()];
    let first = report(f.root.path(), &args)?;
    for entry in conversions(&first) {
        assert_eq!(entry["status"], "shared");
        assert_eq!(entry["shared"], true);
    }
    let identities = local_rows(&f.db)?;
    let db_before = fs::read(f.db.path())?;
    let shared_db = shared.join("catalog.sqlite3");
    let store_before = fs::read(&shared_db)?;
    let preview = report(f.root.path(), &["--shared-root", shared.to_str().unwrap()])?;
    for entry in conversions(&preview) {
        assert_eq!(entry["status"], "reused");
        assert_eq!(entry["shared"], true);
    }
    assert_eq!(fs::read(f.db.path())?, db_before);
    assert_eq!(fs::read(shared_db)?, store_before);
    report(f.root.path(), &args)?;
    assert_eq!(local_rows(&f.db)?, identities);
    let conn = Connection::open(f.db.path())?;
    assert_eq!(
        conn.query_row(
            "SELECT COUNT(*) FROM generation_shared_representations WHERE state='COMMITTED'",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        2
    );
    assert_eq!(conn.query_row("SELECT COUNT(*) FROM events WHERE stage='representations' AND message='project representation sharing committed'",[],|r|r.get::<_,i64>(0))?,2);
    assert!(f.db.verify_generation_head(&f.head)?);
    assert_eq!(
        producer::resources(f.root.path())?
            .pool()
            .snapshot()?
            .memory_bytes,
        0
    );
    Ok(())
}

#[test]
fn exact_generation_filters_and_impossible_complete_memory_fail_without_payloads() -> Result<()> {
    let f = fixture(false)?;
    let selected = report(f.root.path(), &["--generation", &f.head.generation_id])?;
    assert_eq!(conversions(&selected).len(), 2);
    for args in [
        vec!["--generation", "invalid"],
        vec![
            "--generation",
            &f.head.generation_id,
            "--generation",
            &f.head.generation_id,
        ],
    ] {
        assert!(!command(f.root.path(), &args)?.status.success());
    }
    let path = ProjectPaths::new(f.root.path()).config_path;
    let mut config = ProjectConfig::load(&path)?;
    config.resources.memory_mb = 64;
    config.save(&path)?;
    let out = command(f.root.path(), &["--apply"])?;
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("complete phase exceed"));
    assert!(local_rows(&f.db)?.is_empty());
    assert!(
        !f.head
            .payload_path
            .parent()
            .unwrap()
            .join("representations")
            .exists()
    );
    Ok(())
}

#[test]
fn corrupt_required_shared_authority_is_never_hidden_by_reconversion() -> Result<()> {
    let f = fixture(false)?;
    let shared = f.root.path().join("shared");
    let args = ["--apply", "--shared-root", shared.to_str().unwrap()];
    report(f.root.path(), &args)?;
    let identities = local_rows(&f.db)?;
    let conn = Connection::open(f.db.path())?;
    conn.execute(
        "UPDATE generation_shared_representations SET descriptor_sha256=?1",
        ["f".repeat(64)],
    )?;
    let before = fs::read(f.db.path())?;
    for args in [&[][..], &args[..]] {
        let out = command(f.root.path(), args)?;
        assert!(!out.status.success());
        let value = serde_json::from_slice::<Value>(&out.stdout)?;
        assert_eq!(value["complete"], false);
        assert_eq!(
            value["entries"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|entry| entry["failed"] == true)
                .count(),
            1
        );
        assert_eq!(fs::read(f.db.path())?, before);
        assert_eq!(local_rows(&f.db)?, identities);
    }
    assert_eq!(
        producer::resources(f.root.path())?
            .pool()
            .snapshot()?
            .memory_bytes,
        0
    );
    Ok(())
}
