//! Local durable conversion fixture used only by authority/reader protocol tests.
use super::{storage_support::*, support::*};
use anyhow::Result;
use rnaa_core::{Database, generations::GenerationHead};
use std::path::Path;

pub(super) fn local(
    db: &Database,
    bytes: &[u8],
) -> Result<(
    GenerationHead,
    rnaa_core::generations::representations::PublishedRepresentation,
)> {
    let head = publish(db)?;
    let receipt = fixture_candidate(db, &head, bytes)?;
    let resources = resources(db.path().parent().unwrap())?;
    let s = admitted(db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let representation = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    Ok((head, representation))
}
