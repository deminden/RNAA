//! Preview discovery has no writer/publisher capability or inferred file roles.
#[path = "migration/fences.rs"]
mod fences;
use super::support::*;
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig,
    generations::representations::{RepresentationReadSession, RepresentationTextLayout},
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rusqlite::Connection;
use std::{fs, path::Path, sync::Arc};

fn reader(
    db: &Database,
    resources: &ExecutionResources,
    full: bool,
) -> Result<RepresentationReadSession> {
    let metadata = db.representation_metadata_plan()?;
    let work = if full {
        db.representation_migration_work()?
    } else {
        ResourceRequest {
            disks: vec![DiskRequest {
                path: db.path().parent().unwrap().into(),
                bytes: 64 * 1024,
            }],
            ..ResourceRequest::default()
        }
    };
    let reserved =
        Arc::new(resources.reserve("migration-preview", metadata.with_work(work)?, &|| Ok(()))?);
    db.representation_read_session(metadata, reserved, &|| Ok(()))?
        .context("fixture unexpectedly busy")
}

#[test]
fn preview_keeps_original_roles_and_layout_without_creating_representations() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let before = fs::read(db.path())?;
    let readonly = Database::open_representation_inspection(root.path())?;
    assert!(
        readonly
            .set_project_config(&ProjectConfig::default())
            .is_err()
    );
    let read = reader(&readonly, &resources, true)?;
    let catalog = read.migration_catalog(&[], &|| Ok(()))?;
    assert!(catalog.skipped_generations.is_empty());
    assert_eq!(catalog.entries.len(), 4);
    assert_eq!(
        catalog
            .entries
            .iter()
            .filter(|file| file.skip_reason.is_none())
            .count(),
        2
    );
    let plain = catalog
        .entries
        .iter()
        .find(|file| file.original.path.ends_with("/gene_counts.tsv"))
        .unwrap();
    let proof = read.source_proof(
        &plain.generation_id,
        Path::new(&plain.original.path),
        &|| Ok(()),
    )?;
    // Sample labels named like annotation columns do not turn a plain original
    // into an annotated contract; producer evidence supplies the layout.
    assert_eq!(proof.layout(), RepresentationTextLayout::Plain);
    assert_eq!(proof.input(), &plain.original);
    assert_eq!(proof.producer_tool_versions()["rsdeseq2"], "0.4.0");
    let extra = catalog
        .entries
        .iter()
        .find(|file| file.original.path.ends_with("/selected_matrix.tsv"))
        .unwrap();
    assert_eq!(
        extra.skip_reason.as_deref(),
        Some("sealed_unregistered_file_requires_separate_authority")
    );
    assert!(
        read.source_proof(
            &extra.generation_id,
            Path::new(&extra.original.path),
            &|| Ok(())
        )
        .is_err()
    );
    assert_eq!(fs::read(db.path())?, before);
    assert!(
        !head
            .payload_path
            .parent()
            .unwrap()
            .join("representations")
            .exists()
    );
    assert!(!root.path().join("shared").exists());
    assert_eq!(
        Connection::open(db.path())?.query_row(
            "SELECT count(*) FROM generation_representations",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        0
    );
    drop(read);
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn preview_requires_complete_frames_and_refuses_invalid_selection_or_cancellation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let readonly = Database::open_representation_inspection(root.path())?;
    let insufficient = reader(&readonly, &resources, false)?;
    assert!(
        format!(
            "{:#}",
            insufficient.migration_catalog(&[], &|| Ok(())).unwrap_err()
        )
        .contains("complete decoder memory")
    );
    drop(insufficient);
    let read = reader(&readonly, &resources, true)?;
    for ids in [
        vec!["invalid".into()],
        vec![head.generation_id.clone(), head.generation_id.clone()],
        vec![uuid::Uuid::new_v4().to_string()],
    ] {
        assert!(read.migration_catalog(&ids, &|| Ok(())).is_err());
    }
    assert!(
        read.migration_catalog(&[], &|| anyhow::bail!("cancelled"))
            .is_err()
    );
    assert_eq!(
        read.migration_catalog(&[head.generation_id], &|| Ok(()))?
            .entries
            .len(),
        4
    );
    drop(read);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    Ok(())
}

#[test]
fn apply_cannot_promote_until_real_readers_release_project_exclusion() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    publish(&db)?;
    let resources = resources(root.path())?;
    let readonly = Database::open_representation_inspection(root.path())?;
    let read = reader(&readonly, &resources, false)?;
    let before = fs::read(db.path())?;
    let plan = readonly.representation_metadata_plan()?;
    let request = plan.with_work(ResourceRequest {
        cpu_threads: 1,
        disks: vec![DiskRequest {
            path: db.path().parent().unwrap().into(),
            bytes: 16 * 1024 * 1024,
        }],
        ..ResourceRequest::default()
    })?;
    let work = Arc::new(resources.reserve("apply", request.clone(), &|| Ok(()))?);
    assert!(
        readonly
            .representation_migration_session(plan, work.clone(), &|| Ok(()))?
            .is_none()
    );
    assert_eq!(fs::read(db.path())?, before);
    drop(work);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 1);
    drop(read);
    let work = Arc::new(resources.reserve("apply", request, &|| Ok(()))?);
    let session = readonly
        .representation_migration_session(plan, work.clone(), &|| Ok(()))?
        .context("released reader still blocked migration")?;
    drop(session);
    drop(work);
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn inspected_sharing_uses_private_maintenance_authority_and_preserves_repeat_identity() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (_head, local) = super::local_fixture::local(
        &db,
        b"Controlled storage protocol bytes, not scientific HDF5",
    )?;
    let readonly = Database::open_representation_inspection(root.path())?;
    let config = rnaa_core::resources::ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    let target = root.path().join("shared");
    let one = readonly.share_inspected_representation(
        local.operation_id(),
        &target,
        &config,
        0,
        &|| Ok(()),
    )?;
    assert!(!one.report().busy);
    let first = serde_json::to_value(one.report())?;
    assert!(one.report().representation.is_some());
    drop(one);
    let again = readonly.share_inspected_representation(
        local.operation_id(),
        &target,
        &config,
        0,
        &|| Ok(()),
    )?;
    assert_eq!(serde_json::to_value(again.report())?, first);
    drop(again);
    assert!(
        readonly
            .set_project_config(&ProjectConfig::default())
            .is_err()
    );
    let conn = Connection::open(db.path())?;
    assert_eq!(conn.query_row("SELECT COUNT(*) FROM events WHERE stage='representations' AND message='project representation sharing committed'",[],|r|r.get::<_,i64>(0))?,1);
    assert_eq!(
        conn.query_row(
            "SELECT COUNT(*) FROM generation_shared_representations WHERE state='COMMITTED'",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        1
    );
    Ok(())
}

#[test]
fn sharing_rejects_future_project_before_store_creation_or_journal_changes() -> Result<()> {
    for inspection in [true, false] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let (_head, local) = super::local_fixture::local(&db, b"Controlled storage fixture")?;
        let readonly = Database::open_representation_inspection(root.path())?;
        let conn = Connection::open(db.path())?;
        conn.execute(
            "INSERT INTO schema_migrations(version,applied_at) VALUES('9999_future','held')",
            [],
        )?;
        conn.pragma_update(None, "journal_mode", "DELETE")?;
        drop(conn);
        let before = fs::read(db.path())?;
        let config = rnaa_core::resources::ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 2,
            memory_mb: 1024,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        };
        let target = root.path().join("missing-shared");
        let result = if inspection {
            readonly.share_inspected_representation(
                local.operation_id(),
                &target,
                &config,
                0,
                &|| Ok(()),
            )
        } else {
            db.share_representation(local.operation_id(), &target, &config, &|| Ok(()))
        };
        assert!(result.is_err());
        assert!(!target.exists());
        assert_eq!(fs::read(db.path())?, before);
        assert_eq!(
            Connection::open(db.path())?
                .pragma_query_value(None, "journal_mode", |r| r.get::<_, String>(0))?,
            "delete"
        );
    }
    Ok(())
}

#[test]
fn inspected_sharing_rejects_its_own_retained_memory_before_store_creation() -> Result<()> {
    use rnaa_core::resources::{ReservationOwner, ResourceConfig};
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (_, local) = super::local_fixture::local(&db, b"Controlled storage fixture")?;
    let readonly = Database::open_representation_inspection(root.path())?;
    let config = ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    let resources = ExecutionResources::open(
        &config,
        ReservationOwner {
            project_root: root.path().into(),
            attempt_id: uuid::Uuid::new_v4().to_string(),
            stage: "migration-report".into(),
            run_accession: None,
        },
    )?;
    let frame = resources.reserve(
        "report",
        ResourceRequest {
            cpu_threads: 0,
            memory_bytes: config.limits()?.memory_bytes,
            disks: vec![],
        },
        &|| Ok(()),
    )?;
    let target = root.path().join("missing-shared");
    let error = readonly.share_inspected_representation(
        local.operation_id(),
        &target,
        &config,
        frame.snapshot().requested.memory_bytes,
        &|| Ok(()),
    );
    let Err(error) = error else {
        anyhow::bail!("sharing accepted impossible combined memory")
    };
    assert!(format!("{error:#}").contains("retained migration state"));
    assert!(!target.exists());
    assert_eq!(
        resources.pool().snapshot()?.memory_bytes,
        config.limits()?.memory_bytes
    );
    drop(frame);
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}
