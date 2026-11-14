//! Operational upgrade authority must not invoke generic project backfills.
use super::*;
use crate::resources::{
    DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
};

fn legacy() -> Result<(tempfile::TempDir, Database, ExecutionResources)> {
    let root = tempfile::tempdir()?;
    let project = std::fs::canonicalize(root.path())?;
    let path = project.join("state.sqlite");
    let conn = Connection::open(&path)?;
    for (version, sql) in MIGRATIONS.iter().take(22) {
        conn.execute_batch(sql)?;
        conn.execute(
            "INSERT INTO schema_migrations(version,applied_at) VALUES(?1,?2)",
            params![version, now_rfc3339()],
        )?;
    }
    conn.execute("INSERT INTO projects(project_id,root_dir,created_at,config_json) VALUES('format-preview-test',?1,?2,?3)",params![project.display().to_string(),now_rfc3339(),serde_json::to_string(&ProjectConfig::default())?])?;
    conn.execute("INSERT INTO runs(project_id,study_accession,run_accession,library_layout,urls_json,md5_json,bytes_json,remote_files_json,metadata_json,state,updated_at) VALUES('format-preview-test','study','RUN1','SINGLE','[]','[]','[]','[]','{\"condition\":\"DMSO\"}','VERIFIED',?1)",[now_rfc3339()])?;
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM run_metadata", [], |row| row
            .get::<_, i64>(0))?,
        0
    );
    conn.pragma_update(None, "journal_mode", "DELETE")?;
    drop(conn);
    let db = Database::open_representation_inspection(&project)?;
    let resources = ExecutionResources::open(
        &ResourceConfig {
            pool_root: project.join("pool").display().to_string(),
            cpu_threads: 2,
            memory_mb: 1024,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: project,
            attempt_id: "format-schema-test".into(),
            stage: "format_migration".into(),
            run_accession: None,
        },
    )?;
    Ok((root, db, resources))
}

fn request(
    db: &Database,
    bytes: u64,
) -> Result<(
    crate::generations::representations::RepresentationMetadataPlan,
    ResourceRequest,
)> {
    let metadata = db.representation_metadata_plan()?;
    let request = metadata.with_work(ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 0,
        disks: vec![DiskRequest {
            path: db.path().parent().unwrap().into(),
            bytes,
        }],
    })?;
    Ok((metadata, request))
}

#[test]
fn operational_upgrade_preserves_original_run_metadata_without_generic_backfill() -> Result<()> {
    let (_root, db, resources) = legacy()?;
    let (metadata, request) = request(&db, 16 * 1024 * 1024)?;
    let work = Arc::new(resources.reserve("apply", request, &|| Ok(()))?);
    let session = db
        .representation_migration_session(metadata, work.clone(), &|| Ok(()))?
        .context("idle migration unexpectedly busy")?;
    let conn = Connection::open(db.path())?;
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
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM generation_representations", [], |r| r
            .get::<_, i64>(0))?,
        0
    );
    assert_eq!(
        conn.query_row(
            "SELECT COUNT(*) FROM generation_shared_representations",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        0
    );
    assert!(
        !db.path()
            .parent()
            .unwrap()
            .join(".rnaa_generations")
            .exists()
    );
    assert!(db.set_project_config(&ProjectConfig::default()).is_err());
    drop(session);
    drop(work);
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn insufficient_catalog_capacity_or_cancellation_cannot_upgrade_or_change_journals() -> Result<()> {
    let (_root, db, resources) = legacy()?;
    let (metadata, request) = request(&db, 64 * 1024)?;
    let before = std::fs::read(db.path())?;
    let work = Arc::new(resources.reserve("insufficient", request, &|| Ok(()))?);
    assert!(
        db.representation_migration_session(metadata, work, &|| Ok(()))
            .is_err()
    );
    let (metadata, request) = self::request(&db, 16 * 1024 * 1024)?;
    let work = Arc::new(resources.reserve("cancelled", request, &|| Ok(()))?);
    assert!(
        db.representation_migration_session(metadata, work, &|| bail!("cancelled"))
            .is_err()
    );
    assert_eq!(std::fs::read(db.path())?, before);
    let conn = Connection::open(db.path())?;
    assert_eq!(
        conn.query_row("SELECT COUNT(*) FROM schema_migrations", [], |r| r
            .get::<_, i64>(0))?,
        22
    );
    assert_eq!(
        conn.pragma_query_value(None, "journal_mode", |r| r.get::<_, String>(0))?,
        "delete"
    );
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    Ok(())
}

#[test]
fn substituted_future_or_unrelated_catalog_is_rejected_before_writer_journal_changes() -> Result<()>
{
    for unrelated in [false, true] {
        let (_root, db, resources) = legacy()?;
        let (metadata, request) = request(&db, 16 * 1024 * 1024)?;
        if unrelated {
            let replacement = db.path().with_extension("replacement");
            let conn = Connection::open(&replacement)?;
            conn.execute_batch("CREATE TABLE unrelated(value TEXT);")?;
            drop(conn);
            std::fs::rename(&replacement, db.path())?;
        } else {
            let conn = Connection::open(db.path())?;
            conn.execute(
                "INSERT INTO schema_migrations(version,applied_at) VALUES('9999_future',?1)",
                [now_rfc3339()],
            )?;
        }
        let before = std::fs::read(db.path())?;
        let work = Arc::new(resources.reserve("reject", request, &|| Ok(()))?);
        assert!(
            db.representation_migration_session(metadata, work, &|| Ok(()))
                .is_err()
        );
        assert_eq!(std::fs::read(db.path())?, before);
        let conn = Connection::open(db.path())?;
        assert_eq!(
            conn.pragma_query_value(None, "journal_mode", |r| r.get::<_, String>(0))?,
            "delete"
        );
        assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    }
    Ok(())
}
