//! Real canonical HDF5 publication from controlled sealed text producers.
#[path = "../../rnaa-core/tests/representations/support.rs"]
mod support;
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig,
    generations::representations::RepresentationTextLayout,
    resources::{DiskRequest, ResourceRequest},
};
use rnaa_stages::format_conversion::{TextInspection, TextLayout};
use std::{fs, path::Path, sync::Arc};

#[test]
fn independently_verified_hdf5_remains_readable_after_staging_is_dropped() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = support::publish(&db)?;
    let resources = support::resources(root.path())?;
    let staging = tempfile::tempdir_in(root.path())?;
    // These literal fixtures have one row and <=4 fields. One complete generous
    // phase avoids any nested resource wait while a codec/source is borrowed.
    let metadata = db.representation_metadata_plan()?;
    let codec = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 256 * 1024 * 1024,
        disks: vec![
            DiskRequest {
                path: std::env::temp_dir(),
                bytes: 64 * 1024 * 1024,
            },
            DiskRequest {
                path: staging.path().into(),
                bytes: 64 * 1024 * 1024,
            },
        ],
    };
    let work = resources.reserve(
        "native-hdf5-publication",
        metadata.with_publication_work(
            codec,
            root.path(),
            head.payload_path.parent().unwrap(),
            64 * 1024 * 1024,
        )?,
        &|| Ok(()),
    )?;
    let s = db
        .representation_session(metadata, Arc::new(work))?
        .context("unexpected project busy")?;
    let mut published = Vec::new();
    for filename in ["gene_counts.tsv", "gene_counts_annotated.tsv"] {
        let source = s.source(
            &head.generation_id,
            &head.payload_path.join("de").join(filename),
            &|| Ok(()),
        )?;
        let layout = match source.proof().layout() {
            RepresentationTextLayout::Plain => TextLayout::Plain,
            RepresentationTextLayout::GeneAnnotations => TextLayout::GeneAnnotations,
        };
        let request = TextInspection::request(source.proof().input())?;
        let inspection = TextInspection::capture(
            source.proof().input(),
            layout,
            s.work_for(request)?,
            root.path(),
            &|| Ok(()),
        )?;
        let plan = inspection.plan(
            s.work_for(inspection.planning_request()?)?,
            root.path(),
            &|| Ok(()),
        )?;
        let converted = plan.convert(
            s.work_for(plan.request(staging.path())?)?,
            root.path(),
            staging.path(),
            &|| Ok(()),
        )?;
        let ephemeral = converted.receipt().derived.path.clone();
        let durable = converted.publish(&source, &|| Ok(()))?;
        assert_eq!(durable.conversion().semantic_sha256, plan.semantic_sha256());
        assert_eq!(
            durable
                .source()
                .producer_tool_versions()
                .get("rsdeseq2")
                .map(String::as_str),
            Some("0.4.0")
        );
        drop(converted);
        assert!(!Path::new(&ephemeral).exists());
        let view = source
            .published(durable.operation_id(), &|| Ok(()))?
            .context("new representation missing")?;
        view.verify(&|| Ok(()))?;
        let mut projected = Vec::new();
        rnaa_stages::analysis_tables::export_hdf5(
            view.physical(),
            &mut projected,
            b'\t',
            durable.conversion().annotated,
            &|| Ok(()),
        )?;
        assert_eq!(projected, fs::read(&view.original().path)?);
        assert_ne!(view.physical().checksum, view.original().checksum);
        assert!(!Path::new(&view.physical().path).starts_with(&head.payload_path));
        published.push(durable);
    }
    drop(s);
    drop(staging);
    assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    let db = Database::open(root.path())?;
    let s = support::session(&db, &resources)?;
    for durable in published {
        let source = s.source(
            &head.generation_id,
            Path::new(&durable.conversion().source.path),
            &|| Ok(()),
        )?;
        let view = source
            .published(durable.operation_id(), &|| Ok(()))?
            .context("published HDF5 disappeared after reopen")?;
        view.verify(&|| Ok(()))?;
        assert!(view.physical().matches_file()?);
    }
    drop(s);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}
