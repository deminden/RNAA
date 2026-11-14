//! Real canonical HDF5 publication from controlled sealed text producers.
#[path = "../../rnaa-core/tests/representations/support.rs"]
mod support;
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig,
    generations::representations::RepresentationTextLayout,
    resources::{DiskRequest, ResourceConfig, ResourceRequest},
    shared_store::SharedStore,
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
    // Codec staging is gone before the independent global sharing phase. These
    // two real HDF5 encodings must remain decodable from their pinned blobs;
    // the normal-reader selector is exercised independently below.
    let config = ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    let store = SharedStore::open(&root.path().join("shared"))?;
    for durable in &published {
        let report =
            db.share_representation(durable.operation_id(), store.root(), &config, &|| Ok(()))?;
        assert!(!report.report().busy);
        assert_eq!(
            report.report().representation.as_ref().unwrap().physical(),
            &durable.conversion().derived
        );
        let reader = store.pin(
            &durable.conversion().derived.checksum,
            "real-hdf5-sharing-test",
        )?;
        let physical = rnaa_core::ManifestArtifact {
            path: reader.record().storage_path.clone(),
            ..durable.conversion().derived.clone()
        };
        assert!(physical.matches_file()?);
        let mut projected = Vec::new();
        // The codec receipt supplies the format explicitly. Raw content-addressed
        // paths have no extension; filename-based normal dispatch is not used.
        let matrix = rnaa_stages::matrix_io::open_hdf5(&physical, &|| Ok(()))?;
        assert_eq!(
            matrix.shape().kind,
            rnaa_formats::matrix_h5::MatrixKind::Counts
        );
        matrix.export(
            &mut projected,
            b'\t',
            durable.conversion().annotated,
            &|| Ok(()),
        )?;
        assert_eq!(projected, fs::read(&durable.conversion().source.path)?);
    }
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    let db = Database::open(root.path())?;
    let s = support::session(&db, &resources)?;
    for durable in &published {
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
    // Normal read authority is shared and read-only; it does not use the
    // maintenance source/codec capability and selects the extensionless blob.
    for durable in &published {
        let metadata = db
            .representation_read_metadata_plan()?
            .context("reader metadata missing")?;
        let mut inspect = metadata.request();
        inspect.disks.push(DiskRequest {
            path: root.path().into(),
            bytes: 64 * 1024,
        });
        let inspect = Arc::new(resources.reserve("reader-inspect", inspect, &|| Ok(()))?);
        let read = db
            .representation_read_session(metadata, inspect.clone(), &|| Ok(()))?
            .context("unexpected reader contention")?;
        let choice = read
            .plan_selection(
                &head.generation_id,
                &durable.conversion().source,
                &|| Ok(()),
            )?
            .context("normal reader did not select durable conversion")?;
        assert!(Path::new(&choice.physical().path).extension().is_none());
        assert_ne!(choice.original().checksum, choice.physical().checksum);
        let request = rnaa_stages::format_conversion::projection::request(&choice)?;
        drop(read);
        drop(inspect);
        let work =
            Arc::new(
                resources.reserve("reader-project", metadata.with_work(request)?, &|| Ok(()))?,
            );
        let read = db
            .representation_read_session(metadata, work.clone(), &|| Ok(()))?
            .context("normal reader became busy")?;
        let rnaa_core::generations::representations::RepresentationReadOutcome::Ready(view) =
            read.select_plan(&choice, &|| Ok(()))?
        else {
            anyhow::bail!("normal reader could not pin planned conversion")
        };
        let mut bytes = Vec::new();
        rnaa_stages::format_conversion::projection::project(&view, &mut bytes, b'\t', &|| Ok(()))?;
        assert_eq!(bytes, fs::read(&durable.conversion().source.path)?);
        assert_eq!(view.original(), &durable.conversion().source);
        assert_eq!(view.conversion().annotated, durable.conversion().annotated);
        view.verify(&|| Ok(()))?;
    }
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}
