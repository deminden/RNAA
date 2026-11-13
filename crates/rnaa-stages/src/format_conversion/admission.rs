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
    let needs = request
        .disks
        .iter()
        .map(|disk| Ok((std::fs::canonicalize(&disk.path)?, disk.bytes)))
        .collect::<Result<Vec<_>>>()?;
    let available = snapshot
        .requested
        .disks
        .iter()
        .map(|disk| Ok((std::fs::canonicalize(&disk.path)?, disk.bytes)))
        .collect::<Result<Vec<_>>>()?;
    // There are at most two destinations: private source and derived staging.
    // Per-target checks alone could spend a common ancestor allowance twice.
    if needs.len() > 2 {
        bail!("unexpected conversion disk destination count");
    }
    let sum = |selected: &dyn Fn(&Path) -> bool| {
        available
            .iter()
            .filter(|(path, _)| selected(path))
            .try_fold(0_u64, |sum, (_, bytes)| {
                sum.checked_add(*bytes)
                    .context("conversion disk allowance overflow")
            })
    };
    for (path, bytes) in &needs {
        if sum(&|ancestor| path.starts_with(ancestor))? < *bytes {
            bail!("retained conversion requires the complete destination disk allowance");
        }
    }
    let total = needs.iter().try_fold(0_u64, |sum, (_, n)| {
        sum.checked_add(*n)
            .context("conversion disk promise overflow")
    })?;
    if sum(&|ancestor| needs.iter().any(|(path, _)| path.starts_with(ancestor)))? < total {
        bail!("retained conversion cannot reuse one disk allowance for source and output");
    }
    Ok(())
}
