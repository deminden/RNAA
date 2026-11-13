//! Controlled storage fixtures; these bytes do not pretend to be native HDF5.
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ManifestArtifact,
    generations::{
        GenerationHead,
        representations::{ConversionKind, ConversionReceipt, RepresentationSession},
    },
    resources::{ExecutionResources, ResourceRequest},
};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};
pub(super) fn codec_request() -> ResourceRequest {
    ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 64 * 1024,
        disks: vec![],
    }
}
pub(super) fn admitted(
    db: &Database,
    resources: &ExecutionResources,
    head: &GenerationHead,
    maximum: u64,
) -> Result<RepresentationSession> {
    let plan = db.representation_metadata_plan()?;
    let request = plan.with_publication_work(
        codec_request(),
        db.path().parent().unwrap(),
        head.payload_path.parent().unwrap(),
        maximum,
    )?;
    let work = resources.reserve("publication", request, &|| Ok(()))?;
    db.representation_session(plan, Arc::new(work))?
        .context("unexpected busy publication fixture")
}
pub(super) fn fixture_candidate(
    db: &Database,
    head: &GenerationHead,
    bytes: &[u8],
) -> Result<ConversionReceipt> {
    let path = db
        .path()
        .parent()
        .unwrap()
        .join("controlled-derived-storage-fixture.bin");
    fs::write(&path, bytes)?;
    let source =
        ManifestArtifact::snapshot("COUNTS", &head.payload_path.join("de/gene_counts.tsv"))?;
    Ok(ConversionReceipt {
        contract: "rnaa-retained-text-to-hdf5-v1".into(),
        converter_version: env!("CARGO_PKG_VERSION").into(),
        dependency_lock_sha256: "1".repeat(64),
        converter_build_sha256: "2".repeat(64),
        kind: ConversionKind::Counts,
        semantic_sha256: source.checksum.clone(),
        source,
        derived: ManifestArtifact::snapshot("COUNTS", &path)?,
        rows: 1,
        columns: 3,
        annotated: false,
    })
}
pub(super) fn operation(root: &Path) -> Result<Option<PathBuf>> {
    let directory = root.join("representations");
    if !directory.exists() {
        return Ok(None);
    }
    let mut entries = fs::read_dir(directory)?;
    let first = entries.next().transpose()?.map(|e| e.path());
    assert!(entries.next().is_none());
    Ok(first)
}
pub(super) fn frozen_science(db: &Database, id: &str) -> Result<(String, String, String)> {
    Ok(rusqlite::Connection::open(db.path())?.query_row("SELECT inventory_json,artifacts_json,request_sha256 FROM artifact_generations WHERE generation_id=?1",[id],|r|Ok((r.get(0)?,r.get(1)?,r.get(2)?)))?)
}

// Explicit trusted test codec double for the storage protocol. It verifies only
// controlled byte fixtures; real canonical semantic verification has separate tests.
pub(super) fn publish_fixture(
    source: &rnaa_core::generations::representations::RepresentationSource<'_>,
    receipt: &ConversionReceipt,
    request: ResourceRequest,
    maximum: u64,
    check: &impl Fn() -> Result<()>,
) -> Result<rnaa_core::generations::representations::PublishedRepresentation> {
    struct FixtureCodec<'a> {
        receipt: &'a ConversionReceipt,
        work: &'a rnaa_core::resources::ResourceReservation,
        request: ResourceRequest,
        maximum: u64,
    }
    impl rnaa_core::generations::representations::VerifiedRepresentation for FixtureCodec<'_> {
        fn receipt(&self) -> &ConversionReceipt {
            self.receipt
        }
        fn work(&self) -> &rnaa_core::resources::ResourceReservation {
            self.work
        }
        fn request(&self) -> ResourceRequest {
            self.request.clone()
        }
        fn maximum_output_bytes(&self) -> u64 {
            self.maximum
        }
        fn reauthenticate(&self, check: &dyn Fn() -> Result<()>) -> Result<()> {
            if !self.receipt.derived.matches_file_checked(check)? {
                anyhow::bail!("controlled storage fixture changed");
            }
            Ok(())
        }
    }
    let work = source.publication_work_for(request.clone(), maximum)?;
    source.publish_verified(
        &FixtureCodec {
            receipt,
            work,
            request,
            maximum,
        },
        check,
    )
}
