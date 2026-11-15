//! Controlled byte/metadata fixtures for the core authority boundary. Actual
//! published historical native producers are qualified separately.
use super::support::*;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig,
    generations::representations::{RepresentationRequestEvidence, RepresentationTextLayout},
    resources::{ExecutionResources, ResourceRequest},
};
use std::{fs, path::Path, sync::Arc};

#[test]
fn genuine_exclusion_and_allowance_outlive_the_callers_work_handle() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let plan = db.representation_metadata_plan()?;
    let work = Arc::new(resources.reserve("metadata", plan.request(), &|| Ok(()))?);
    let session = db.representation_session(plan, work.clone())?.unwrap();
    drop(work);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 1);
    let source = session.source(
        &head.generation_id,
        &head.payload_path.join("de/gene_counts.tsv"),
        &|| Ok(()),
    )?;
    assert_eq!(source.proof().layout(), RepresentationTextLayout::Plain);
    assert_eq!(source.proof().input().kind, "COUNTS");
    assert_eq!(
        source.proof().request_evidence(),
        RepresentationRequestEvidence::CatalogAndProducer
    );
    assert_eq!(
        source
            .proof()
            .producer_tool_versions()
            .get("rsdeseq2")
            .map(String::as_str),
        Some("0.4.0")
    );
    source.verify(&|| Ok(()))?;
    assert!(
        db.generation_gc(rnaa_core::generations::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 1
        })?
        .busy
    );
    drop(source);
    drop(session);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn layout_uses_original_roles_and_producer_contract_not_ambiguous_headers() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let session = session(&db, &resources)?;
    for (name, layout) in [
        ("gene_counts.tsv", RepresentationTextLayout::Plain),
        (
            "gene_counts_annotated.tsv",
            RepresentationTextLayout::GeneAnnotations,
        ),
    ] {
        let source = session.source(
            &head.generation_id,
            &head.payload_path.join("de").join(name),
            &|| Ok(()),
        )?;
        assert_eq!(source.proof().layout(), layout);
    }
    assert!(
        session
            .source(
                &head.generation_id,
                &head.payload_path.join("de/selected_matrix.tsv"),
                &|| Ok(())
            )
            .is_err(),
        "unregistered files cannot gain a scientific role from their names"
    );
    Ok(())
}

#[test]
fn undersized_changed_and_foreign_admissions_fail_before_source_use() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let plan = db.representation_metadata_plan()?;
    let mut request = plan.request();
    request.memory_bytes -= 1;
    let work = resources.reserve("short", request, &|| Ok(()))?;
    assert!(db.representation_session(plan, Arc::new(work)).is_err());
    let foreign = tempfile::tempdir()?;
    let other = resources_for_foreign(foreign.path())?;
    let work = other.reserve("foreign", plan.request(), &|| Ok(()))?;
    assert!(db.representation_session(plan, Arc::new(work)).is_err());
    let plan = db.representation_metadata_plan()?;
    let work = Arc::new(resources.reserve("changed", plan.request(), &|| Ok(()))?);
    let conn = rusqlite::Connection::open(db.path())?;
    conn.execute(
        "UPDATE artifact_generations SET inventory_json=inventory_json||' ' WHERE generation_id=?1",
        [&head.generation_id],
    )?;
    assert!(
        db.representation_session(plan, work).is_err(),
        "catalog growth during a wait must require replanning"
    );
    Ok(())
}
fn resources_for_foreign(root: &Path) -> Result<ExecutionResources> {
    resources(root)
}

#[test]
fn source_revalidation_detects_tampered_registration_and_cancellation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let session = session(&db, &resources)?;
    let path = head.payload_path.join("de/gene_counts.tsv");
    let source = session.source(&head.generation_id, &path, &|| Ok(()))?;
    let original = fs::read(&path)?;
    let error = source
        .verify(&|| bail!("controlled source cancellation"))
        .unwrap_err();
    assert!(format!("{error:#}").contains("controlled source cancellation"));
    let conn = rusqlite::Connection::open(db.path())?;
    conn.execute("UPDATE artifact_generations SET artifacts_json=replace(artifacts_json,'Counts','Vst') WHERE generation_id=?1",[&head.generation_id])?;
    assert!(source.verify(&|| Ok(())).is_err());
    assert_eq!(fs::read(path)?, original);
    Ok(())
}

#[test]
fn codec_and_metadata_cannot_spend_the_same_memory_allowance_twice() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let _head = publish(&db)?;
    let resources = resources(root.path())?;
    let plan = db.representation_metadata_plan()?;
    let codec = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 32 * 1024 * 1024,
        disks: vec![],
    };
    let session = session(&db, &resources)?;
    assert!(session.work_for(codec.clone()).is_err());
    drop(session);
    let work = resources.reserve("combined", plan.with_work(codec.clone())?, &|| Ok(()))?;
    let session = db.representation_session(plan, Arc::new(work))?.unwrap();
    assert!(session.work_for(codec).is_ok());
    Ok(())
}

#[test]
fn sealed_head_columns_and_oversized_subjects_are_checked_before_use() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let session = session(&db, &resources)?;
    let conn = rusqlite::Connection::open(db.path())?;
    conn.execute(
        "UPDATE artifact_generations SET stage=?1 WHERE generation_id=?2",
        rusqlite::params!["corrupt", head.generation_id],
    )?;
    let error = session
        .source(
            &head.generation_id,
            &head.payload_path.join("de/gene_counts.tsv"),
            &|| Ok(()),
        )
        .err()
        .context("substituted head was accepted")?;
    assert!(format!("{error:#}").contains("sealed head"));
    conn.execute(
        "UPDATE artifact_generations SET stage=?1,subject=?2 WHERE generation_id=?3",
        rusqlite::params![head.stage, "x".repeat(1024 * 1024), head.generation_id],
    )?;
    let error = session
        .source(
            &head.generation_id,
            &head.payload_path.join("de/gene_counts.tsv"),
            &|| Ok(()),
        )
        .err()
        .context("oversized subject was accepted")?;
    assert!(
        format!("{error:#}").contains("admitted"),
        "oversized borrowed catalog text must fail its bound: {error:#}"
    );
    Ok(())
}

#[test]
fn request_evidence_preserves_unindexed_and_opaque_history_without_inventing_metadata() -> Result<()>
{
    use RepresentationRequestEvidence::*;
    for (indexed, embedded, expected) in [
        (true, true, CatalogAndProducer),
        (true, false, Catalog),
        (false, true, SealedProducer),
        (false, false, OpaqueOriginalSeal),
    ] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish_evidence(&db, indexed, embedded, None)?;
        let resources = resources(root.path())?;
        let session = session(&db, &resources)?;
        let source = session.source(
            &head.generation_id,
            &head.payload_path.join("de/gene_counts.tsv"),
            &|| Ok(()),
        )?;
        assert_eq!(source.proof().request_evidence(), expected);
        let connection = rusqlite::Connection::open(db.path())?;
        let rows: i64 =
            connection.query_row("SELECT COUNT(*) FROM scientific_requests", [], |row| {
                row.get(0)
            })?;
        assert_eq!(
            rows,
            i64::from(indexed),
            "source inspection must not index or invent historical metadata"
        );
    }
    Ok(())
}

#[test]
fn healthy_producer_evidence_cannot_hide_corrupt_indexed_request_metadata() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let resources = resources(root.path())?;
    let session = session(&db, &resources)?;
    let path = head.payload_path.join("de/gene_counts.tsv");
    let source = session.source(&head.generation_id, &path, &|| Ok(()))?;
    let bytes = fs::read(&path)?;
    let connection = rusqlite::Connection::open(db.path())?;
    assert_eq!(connection.execute("UPDATE scientific_requests SET request_json=replace(request_json,'\"fixture\":true','\"fixture\":null') WHERE request_sha256=?1",[&head.request_sha256])?,1);
    let error = source.verify(&|| Ok(())).unwrap_err();
    assert!(
        format!("{error:#}").contains("scientific request catalog"),
        "corrupt catalog request must not fall back to a healthy sealed producer: {error:#}"
    );
    assert_eq!(fs::read(path)?, bytes);
    Ok(())
}
