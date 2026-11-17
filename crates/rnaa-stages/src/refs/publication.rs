//! Reference adapter for the common owned payload publisher.
use super::*;
#[cfg(test)]
use crate::payload_publication::{locations, views};
#[cfg(test)]
use rnaa_core::resources::{Admission, DiskRequest, ResourceRequest};
#[cfg(test)]
use rnaa_core::shared_store::SharedStore;
#[cfg(test)]
use std::{
    path::Path,
    time::{Duration, Instant},
};
#[cfg(test)]
mod tests;

pub(super) fn prepare(
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    payload: crate::payload_publication::Payload<'_>,
    check: &impl Fn() -> Result<()>,
    validate_policy: &impl Fn(&Database) -> Result<()>,
) -> Result<crate::payload_publication::Prepared> {
    crate::payload_publication::prepare(db, generation, paths, config, payload, check, &|db, _| {
        validate_policy(db)
    })
}
