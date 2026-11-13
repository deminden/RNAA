use super::*;

pub(super) fn validate(
    work: &ResourceReservation,
    project: &Path,
    request: &ResourceRequest,
) -> Result<()> {
    let snapshot = work.snapshot();
    if std::fs::canonicalize(project)? != snapshot.owner.project_root
        || snapshot.requested.cpu_threads < request.cpu_threads
        || snapshot.requested.memory_bytes < request.memory_bytes
    {
        bail!("retained conversion requires its project CPU and complete memory allowance");
    }
    if request.disks.len() > 2 {
        bail!("unexpected conversion disk destination count");
    }
    rnaa_core::resources::validate_disk_destinations(&snapshot.requested.disks, &request.disks)
}
