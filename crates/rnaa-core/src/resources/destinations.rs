//! Match simultaneous disk needs to actual promised paths and filesystems.
use super::DiskRequest;
#[cfg(unix)]
use super::files;
use anyhow::{Context, Result, bail};
#[cfg(unix)]
use std::os::unix::fs::MetadataExt;
use std::path::PathBuf;

#[cfg(unix)]
fn location(request: &DiskRequest) -> Result<(PathBuf, u64, u64)> {
    let path = files::existing_path(&request.path)?;
    let device = path.metadata()?.dev();
    Ok((path, device, request.bytes))
}
#[cfg(not(unix))]
fn location(_: &DiskRequest) -> Result<(PathBuf, u64, u64)> {
    bail!("disk destination validation requires a qualified Unix filesystem")
}
/// Check every subset of at most eight simultaneous destinations. An allowance
/// may cover descendants on its own filesystem; it cannot be spent again for
/// another destination or redirected through a different mounted filesystem.
/// Callers additionally retain/validate the actual reservation and CPU/memory.
pub fn validate_disk_destinations(available: &[DiskRequest], needed: &[DiskRequest]) -> Result<()> {
    if needed.len() > 8 {
        bail!("too many simultaneous disk destinations");
    }
    let needs = needed.iter().map(location).collect::<Result<Vec<_>>>()?;
    let promises = available.iter().map(location).collect::<Result<Vec<_>>>()?;
    for mask in 1..(1usize << needs.len()) {
        let selected = needs
            .iter()
            .enumerate()
            .filter(|(n, _)| mask & (1 << n) != 0)
            .map(|(_, v)| v)
            .collect::<Vec<_>>();
        let total = selected.iter().try_fold(0u64, |sum, (_, _, bytes)| {
            sum.checked_add(*bytes)
                .context("destination disk byte sum overflow")
        })?;
        let capacity = promises
            .iter()
            .filter(|(ancestor, device, _)| {
                selected
                    .iter()
                    .any(|(path, target, _)| device == target && path.starts_with(ancestor))
            })
            .try_fold(0u64, |sum, (_, _, bytes)| {
                sum.checked_add(*bytes)
                    .context("destination disk promise overflow")
            })?;
        if capacity < total {
            bail!("destination disk promises do not cover simultaneous paths on their filesystems");
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn subset_bottlenecks_are_rejected_even_when_total_bytes_and_each_target_fit() -> Result<()> {
        let root = tempfile::tempdir()?;
        let a = root.path().join("a");
        let b = root.path().join("b");
        std::fs::create_dir(&a)?;
        std::fs::create_dir(&b)?;
        let needs = [
            DiskRequest {
                path: a.clone(),
                bytes: 8,
            },
            DiskRequest {
                path: b.clone(),
                bytes: 8,
            },
            DiskRequest {
                path: root.path().into(),
                bytes: 24,
            },
        ];
        let invalid = [
            DiskRequest {
                path: root.path().into(),
                bytes: 24,
            },
            DiskRequest {
                path: a.clone(),
                bytes: 16,
            },
        ];
        assert!(validate_disk_destinations(&invalid, &needs).is_err());
        let valid = [
            DiskRequest {
                path: root.path().into(),
                bytes: 24,
            },
            DiskRequest { path: a, bytes: 8 },
            DiskRequest { path: b, bytes: 8 },
        ];
        validate_disk_destinations(&valid, &needs)
    }
    #[cfg(target_os = "linux")]
    #[test]
    fn an_ancestor_on_another_filesystem_cannot_cover_tmpfs() -> Result<()> {
        let root = std::path::Path::new("/");
        let tmpfs = std::path::Path::new("/dev/shm");
        assert_ne!(
            root.metadata()?.dev(),
            tmpfs.metadata()?.dev(),
            "this Linux qualification requires the standard /dev/shm tmpfs"
        );
        let needs = [DiskRequest {
            path: tmpfs.into(),
            bytes: 1,
        }];
        assert!(
            validate_disk_destinations(
                &[DiskRequest {
                    path: root.into(),
                    bytes: 4096
                }],
                &needs
            )
            .is_err()
        );
        validate_disk_destinations(
            &[DiskRequest {
                path: tmpfs.into(),
                bytes: 1,
            }],
            &needs,
        )
    }
}
