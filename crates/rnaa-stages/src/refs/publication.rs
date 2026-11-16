//! Reference adapter for the common owned payload publisher.
use super::*;
#[cfg(test)]
use crate::payload_publication::{locations, views};
#[cfg(test)]
use rnaa_core::resources::{Admission, DiskRequest, ResourceRequest};
use rnaa_core::resources::{ExecutionResources, ResourceReservation};
#[cfg(test)]
use rnaa_core::shared_store::SharedStore;
#[cfg(test)]
use std::{
    path::Path,
    time::{Duration, Instant},
};
#[cfg(test)]
mod tests;

#[allow(clippy::too_many_arguments)]
pub(super) fn prepare(
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    outputs: &[(ArtifactKind, PathBuf)],
    resources: &ExecutionResources,
    build: ResourceReservation,
    control_bytes: u64,
    check: &impl Fn() -> Result<()>,
    validate_policy: &impl Fn(&Database) -> Result<()>,
) -> Result<crate::payload_publication::Prepared> {
    crate::payload_publication::prepare(
        db,
        generation,
        paths,
        config,
        outputs,
        resources,
        vec![build],
        control_bytes,
        check,
        &|db, _| validate_policy(db),
    )
}
