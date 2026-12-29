use anyhow::Result;
use rnaa_storage::{
    Fence,
    resources::{
        PoolLimits, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
        ResourceReservation,
    },
};
use std::{
    path::{Path, PathBuf},
    time::Duration,
};

pub(crate) use rnaa_runtime::test_wait::ran_in_own_process;

pub(crate) fn config(
    root: &Path,
    cpu_threads: u64,
    memory_mb: u64,
    wait_seconds: u64,
) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads,
        memory_mb,
        disk_headroom_mb: 0,
        wait_seconds,
    }
}

pub(crate) fn owner(
    project_root: impl Into<PathBuf>,
    stage: &str,
    attempt_id: &str,
    run_accession: Option<&str>,
) -> ReservationOwner {
    ReservationOwner::new(project_root, stage, attempt_id, run_accession)
}

/// Prevent new disk credit while leaving existing claims usable.
pub(crate) fn hold_disk_headroom(
    pool: &ResourcePool,
    limits: PoolLimits,
    owner: ReservationOwner,
    request: ResourceRequest,
) -> Result<ResourceReservation> {
    pool.reserve(
        PoolLimits {
            disk_headroom_bytes: u64::MAX,
            ..limits
        },
        owner,
        request,
        Duration::ZERO,
        &Fence::never(),
    )
}

/// A claim of another command in the same pool.
pub(crate) fn another_command(
    resources: &rnaa_storage::resources::ExecutionResources,
    request: ResourceRequest,
) -> Result<ResourceReservation> {
    ResourcePool::open(resources.pool().root())?.reserve(
        resources.limits(),
        owner("/another", "other", "other", None),
        request,
        Duration::ZERO,
        &Fence::never(),
    )
}
