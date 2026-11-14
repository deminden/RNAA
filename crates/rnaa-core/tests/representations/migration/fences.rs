//! Controlled protocol bytes, not a scientific codec. A stale catalog fence or
//! another converter's pending inode cannot authorize a new migration operation.
use super::super::storage_support::*;
use super::*;
use rnaa_core::generations::representations::{ConversionReceipt, VerifiedRepresentation};
use rnaa_core::resources::ResourceReservation;

struct Codec<'a> {
    receipt: &'a ConversionReceipt,
    work: &'a ResourceReservation,
}
impl VerifiedRepresentation for Codec<'_> {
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
    fn reauthenticate(&self, check: &dyn Fn() -> Result<()>) -> Result<()> {
        anyhow::ensure!(
            self.receipt.derived.matches_file_checked(check)?,
            "fixture changed"
        );
        Ok(())
    }
}
#[test]
fn publication_fence_preserves_matching_pending_inode_and_refuses_other_encoders() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let receipt = fixture_candidate(&db, &head, b"Controlled protocol bytes")?;
    let resources = resources(root.path())?;
    let readonly = Database::open_representation_inspection(root.path())?;
    let capture = || -> Result<_> {
        let read = reader(&readonly, &resources, false)?;
        read.migration_state(&head.generation_id, &receipt.source, &|| Ok(()))
    };
    let empty = capture()?;
    let session = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = session.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let conn = Connection::open(db.path())?;
    let error = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| {
            if conn.query_row(
                "SELECT EXISTS(SELECT 1 FROM generation_representations WHERE state='WRITING')",
                [],
                |r| r.get::<_, bool>(0),
            )? {
                anyhow::bail!("stop after owned inode recorded");
            }
            Ok(())
        },
    )
    .unwrap_err();
    assert!(format!("{error:#}").contains("stop after owned inode"));
    drop(source);
    drop(session);
    let pending = capture()?;
    assert_eq!(pending.pending_operations, 1);
    assert_ne!(pending, empty);
    {
        use rnaa_core::generations::representations::RepresentationEncoding;
        let read = reader(&readonly, &resources, false)?;
        assert!(read.pending_migration_matches(
            &head.generation_id,
            &receipt.source,
            &RepresentationEncoding::from(&receipt),
            &|| Ok(())
        )?);
        let mut different = receipt.clone();
        different.converter_build_sha256 = "3".repeat(64);
        assert!(!read.pending_migration_matches(
            &head.generation_id,
            &receipt.source,
            &RepresentationEncoding::from(&different),
            &|| Ok(())
        )?);
    }
    let before: String = conn.query_row(
        "SELECT file_identity_json FROM generation_representations",
        [],
        |r| r.get(0),
    )?;
    let session = admitted(&db, &resources, &head, receipt.derived.bytes)?;
    let source = session.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let work = source.publication_work_for(codec_request(), receipt.derived.bytes)?;
    let codec = Codec {
        receipt: &receipt,
        work,
    };
    assert!(
        format!(
            "{:#}",
            source
                .validate_migration_publication(&empty, &codec, &|| Ok(()))
                .unwrap_err()
        )
        .contains("operations changed")
    );
    source.validate_migration_publication(&pending, &codec, &|| Ok(()))?;
    let mut different = receipt.clone();
    different.converter_build_sha256 = "3".repeat(64);
    let other = Codec {
        receipt: &different,
        work,
    };
    assert!(
        format!(
            "{:#}",
            source
                .validate_migration_publication(&pending, &other, &|| Ok(()))
                .unwrap_err()
        )
        .contains("another encoder")
    );
    let done = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    assert_eq!(
        conn.query_row(
            "SELECT file_identity_json FROM generation_representations",
            [],
            |r| r.get::<_, String>(0)
        )?,
        before
    );
    assert_eq!(done.conversion().source, receipt.source);
    drop(source);
    drop(session);
    assert_eq!(capture()?.pending_operations, 0);
    assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}
