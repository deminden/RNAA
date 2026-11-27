use rnaa_storage::resources::{ReservationOwner, ResourceConfig};
use std::path::{Path, PathBuf};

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
