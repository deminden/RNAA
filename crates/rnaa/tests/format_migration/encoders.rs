//! A real canonical conversion made by this test executable has a different
//! executable witness from the CLI. Committed data can be reused; unfinished
//! data cannot be abandoned just because the command uses another encoder.
use super::*;
use rnaa_core::resources::{DiskRequest, ResourceRequest};
use rnaa_stages::format_conversion::{TextInspection, TextLayout};
use std::sync::Arc;

fn earlier_encoder(f: &Fixture, pending: bool) -> Result<()> {
    let resources = producer::resources(f.root.path())?;
    let metadata = f.db.representation_metadata_plan()?;
    let codec = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 256 * 1024 * 1024,
        disks: vec![
            DiskRequest {
                path: std::env::temp_dir(),
                bytes: 64 * 1024 * 1024,
            },
            DiskRequest {
                path: f.root.path().into(),
                bytes: 64 * 1024 * 1024,
            },
        ],
    };
    let work = Arc::new(resources.reserve(
        "earlier-encoder",
        metadata.with_publication_work(
            codec,
            f.root.path(),
            f.head.payload_path.parent().unwrap(),
            64 * 1024 * 1024,
        )?,
        &|| Ok(()),
    )?);
    let session =
        f.db.representation_session(metadata, work.clone())?
            .context("fixture busy")?;
    let source = session.source(
        &f.head.generation_id,
        &f.head.payload_path.join("de/gene_counts.tsv"),
        &|| Ok(()),
    )?;
    let inspection = TextInspection::capture(
        source.proof().input(),
        TextLayout::Plain,
        session.work_for(TextInspection::request(source.proof().input())?)?,
        f.root.path(),
        &|| Ok(()),
    )?;
    let plan = inspection.plan(
        session.work_for(inspection.planning_request()?)?,
        f.root.path(),
        &|| Ok(()),
    )?;
    let converted = plan.convert(
        session.work_for(plan.request(f.root.path())?)?,
        f.root.path(),
        f.root.path(),
        &|| Ok(()),
    )?;
    let conn = Connection::open(f.db.path())?;
    let result = converted.publish(&source, &|| {
        if pending
            && conn.query_row(
                "SELECT EXISTS(SELECT 1 FROM generation_representations WHERE state='WRITING')",
                [],
                |r| r.get::<_, bool>(0),
            )?
        {
            anyhow::bail!("controlled earlier encoder interruption");
        }
        Ok(())
    });
    if pending {
        assert!(format!("{:#}", result.unwrap_err()).contains("earlier encoder interruption"));
    } else {
        let result = result?;
        assert!(result.executable().matches_file()?);
    }
    Ok(())
}

#[test]
fn committed_canonical_values_are_reused_across_different_executable_witnesses() -> Result<()> {
    let f = fixture(false)?;
    earlier_encoder(&f, false)?;
    let before = local_rows(&f.db)?;
    let value = report(f.root.path(), &["--apply"])?;
    let reused = conversions(&value)
        .into_iter()
        .find(|entry| entry["operation_id"] == before[0].0)
        .context("earlier conversion not reused")?;
    assert_eq!(reused["status"], "reused");
    let after = local_rows(&f.db)?;
    assert!(after.contains(&before[0]));
    assert_eq!(after.len(), 2);
    assert!(f.db.verify_generation_head(&f.head)?);
    Ok(())
}

#[test]
fn another_executable_pending_operation_remains_protected_without_new_conversion() -> Result<()> {
    let f = fixture(false)?;
    earlier_encoder(&f, true)?;
    let before = local_rows(&f.db)?;
    let preview = report(f.root.path(), &[])?;
    let held = conversions(&preview)
        .into_iter()
        .find(|entry| entry["status"] == "held")
        .context("preview did not report its incompatible pending encoder")?;
    assert_eq!(
        held["hold_reason"],
        "unfinished_conversion_requires_original_encoder"
    );
    assert!(
        conversions(&preview)
            .iter()
            .any(|entry| entry["pending_operations"] == 1)
    );
    let out = command(f.root.path(), &["--apply"])?;
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("another encoder"));
    assert_eq!(local_rows(&f.db)?, before);
    assert_eq!(
        Connection::open(f.db.path())?.query_row(
            "SELECT state FROM generation_representations",
            [],
            |r| r.get::<_, String>(0)
        )?,
        "WRITING"
    );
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
