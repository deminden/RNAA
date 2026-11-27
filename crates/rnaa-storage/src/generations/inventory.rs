//! Complete payload coverage with bounded traversal when inspection is admitted.
use super::GenerationInspectionLimits;
use crate::error::Condition;
use crate::{Database, Fence, ManifestArtifact};
#[cfg(unix)]
use anyhow::Context;
use anyhow::{Result, bail};
#[cfg(unix)]
use rnaa_runtime::file_identity::same_inode;
#[cfg(unix)]
use std::fs;
use std::{collections::BTreeMap, fs::File, path::Path};

#[derive(Clone, Copy)]
pub(super) enum InventoryMode<'a> {
    Inspect,
    /// Estimate admission from expected witnesses when available. The admitted
    /// inspection and sealing steps must still verify the bytes.
    Plan,
    Seal(&'a PayloadDirectory),
    Commit(&'a PayloadDirectory),
}

pub(super) struct PayloadDirectory {
    #[cfg(unix)]
    file: File,
}

impl PayloadDirectory {
    pub(super) fn open(path: &Path) -> Result<Self> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            let file = fs::OpenOptions::new()
                .read(true)
                .custom_flags(libc::O_DIRECTORY | libc::O_NOFOLLOW)
                .open(path)?;
            let directory = Self { file };
            directory.verify(path)?;
            Ok(directory)
        }
        #[cfg(not(unix))]
        {
            let _ = path;
            Ok(Self {})
        }
    }

    pub(super) fn verify(&self, path: &Path) -> Result<()> {
        #[cfg(unix)]
        {
            let opened = self.file.metadata()?;
            let named = path.symlink_metadata()?;
            if named.is_symlink() {
                return Err(symlink_in_payload(path));
            }
            if !named.is_dir() || !same_inode(&opened, &named) {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "generation payload directory was replaced: {}",
                    path.display()
                )));
            }
        }
        #[cfg(not(unix))]
        let _ = path;
        Ok(())
    }

    pub(super) fn protect_file(&self, root: &Path, path: &Path, fence: &Fence<'_>) -> Result<File> {
        let relative = path.strip_prefix(root)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let file = open_payload_file(&self.file, relative)?;
            let metadata = file.metadata()?;
            let named = path.symlink_metadata()?;
            anyhow::ensure!(
                metadata.is_file() && named.is_file() && same_inode(&metadata, &named),
                "generation payload changed before it could be protected: {}",
                path.display()
            );
            let permissions = metadata.permissions();
            if !permissions.readonly() {
                anyhow::ensure!(
                    metadata.nlink() == 1,
                    "cannot seal a writable hardlink: {}",
                    path.display()
                );
                fence.poll()?;
                crate::filesystem::set_read_only(&file, permissions)?;
            }
            Ok(file)
        }
        #[cfg(not(unix))]
        {
            let _ = (relative, fence);
            File::open(path).map_err(Into::into)
        }
    }
}

#[cfg(unix)]
fn open_payload_file(root: &File, relative: &Path) -> Result<File> {
    use std::{
        ffi::CString,
        os::{
            fd::{AsRawFd, FromRawFd},
            unix::ffi::OsStrExt,
        },
        path::Component,
    };
    let mut directory = root.try_clone()?;
    let mut components = relative.components().peekable();
    while let Some(component) = components.next() {
        let Component::Normal(name) = component else {
            bail!("invalid generation payload path")
        };
        let name = CString::new(name.as_bytes())?;
        let mut flags = libc::O_RDONLY | libc::O_NOFOLLOW | libc::O_CLOEXEC | libc::O_NONBLOCK;
        if components.peek().is_some() {
            flags |= libc::O_DIRECTORY;
        }
        // SAFETY: The parent descriptor and NUL-terminated name remain valid for openat.
        let fd = unsafe { libc::openat(directory.as_raw_fd(), name.as_ptr(), flags) };
        if fd < 0 {
            return Err(std::io::Error::last_os_error()).with_context(|| {
                format!("failed to open generation payload {}", relative.display())
            });
        }
        // SAFETY: A successful openat returns a new descriptor owned by this File.
        directory = unsafe { File::from_raw_fd(fd) };
    }
    Ok(directory)
}

impl Database {
    pub(super) fn payload_inventory(&self, root: &Path) -> Result<Vec<ManifestArtifact>> {
        collect_payload(
            root,
            InventoryMode::Inspect,
            self.inspection_limits,
            &[],
            &self.ownership_fence(None),
        )
    }
}

fn symlink_in_payload(path: &Path) -> anyhow::Error {
    Condition::InputChanged.with_message(format_args!(
        "generation cannot contain symlinks: {}",
        path.display()
    ))
}

pub(super) fn payload_entries<'a>(
    root: &'a Path,
    contents_first: bool,
    limits: Option<GenerationInspectionLimits>,
    fence: &'a Fence<'_>,
) -> impl Iterator<Item = Result<walkdir::DirEntry>> + 'a {
    let mut walk = walkdir::WalkDir::new(root)
        .follow_links(false)
        .follow_root_links(false)
        .contents_first(contents_first);
    if let Some(limits) = limits {
        // Keep every allowed ancestor open. Otherwise WalkDir buffers remaining
        // siblings when its descriptor limit forces an ancestor to close.
        walk = walk
            .max_open(limits.max_tree_depth + 2)
            .max_depth(limits.max_tree_depth + 1);
    }
    walk.into_iter().enumerate().map(move |(index, entry)| {
        fence.poll()?;
        let entry = entry?;
        if let Some(limits) = limits
            && (index as u64 >= limits.max_tree_entries || entry.depth() > limits.max_tree_depth)
        {
            return Err(Condition::ResourceRefused.with_message(
                "generation tree exceeds its admitted inspection entry/depth limit",
            ));
        }
        if entry.file_type().is_symlink() {
            return Err(symlink_in_payload(entry.path()));
        }
        if !entry.file_type().is_file() && !entry.file_type().is_dir() {
            return Err(Condition::InputChanged
                .with_message("generation can contain only regular files and directories"));
        }
        Ok(entry)
    })
}

pub(super) fn collect_payload(
    root: &Path,
    mode: InventoryMode<'_>,
    limits: Option<GenerationInspectionLimits>,
    expected: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    if let InventoryMode::Seal(directory) | InventoryMode::Commit(directory) = mode {
        directory.verify(root)?;
    }
    let mut witnesses = BTreeMap::new();
    for file in expected {
        if let Some(prior) = witnesses.insert(Path::new(&file.path), file)
            && matches!(mode, InventoryMode::Inspect)
            && !prior.same_content(file)
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "generation payload witnesses disagree: {}",
                file.path
            )));
        }
    }
    let mut files = Vec::new();
    let mut encoded = 2_u64;
    // Postorder syncs directories after their descendants without keeping
    // a second collection of directory paths.
    for entry in payload_entries(root, true, limits, fence) {
        let entry = entry?;
        if entry.file_type().is_file() {
            let file = inspect_payload_file(
                root,
                entry.path(),
                mode,
                witnesses.remove(entry.path()),
                fence,
            )?;
            if let Some(limits) = limits {
                encoded = encoded
                    .checked_add(crate::util::json_size_checked(&file, fence)?)
                    .and_then(|n| n.checked_add(u64::from(!files.is_empty())))
                    .ok_or_else(|| anyhow::anyhow!("generation inventory size overflow"))?;
                if encoded > limits.max_json_bytes {
                    return Err(Condition::ResourceRefused.with_message(
                        "generation inventory exceeds its admitted encoded-byte limit",
                    ));
                }
            }
            files.push(file);
        } else if matches!(mode, InventoryMode::Seal(_)) {
            File::open(entry.path())?.sync_all()?;
            fence.poll()?;
        }
    }
    if matches!(mode, InventoryMode::Inspect)
        && let Some((path, _)) = witnesses.first_key_value()
    {
        return Err(Condition::InputChanged.with_message(format_args!(
            "expected file is absent from generation payload: {}",
            path.display()
        )));
    }
    fence.poll()?;
    if let InventoryMode::Seal(directory) | InventoryMode::Commit(directory) = mode {
        directory.verify(root)?;
    }
    files.sort_by(|a, b| a.path.cmp(&b.path));
    fence.poll()?;
    Ok(files)
}

fn inspect_payload_file(
    root: &Path,
    path: &Path,
    mode: InventoryMode<'_>,
    expected: Option<&ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    match mode {
        InventoryMode::Inspect | InventoryMode::Plan => {}
        InventoryMode::Seal(directory) => {
            directory.protect_file(root, path, fence)?.sync_all()?;
            fence.poll()?;
        }
        InventoryMode::Commit(_) =>
        {
            #[cfg(unix)]
            if expected.is_some() {
                anyhow::ensure!(
                    path.symlink_metadata()?.permissions().readonly(),
                    "sealed generation payload became writable: {}",
                    path.display()
                );
            }
        }
    }
    if let Some(expected) = expected {
        if matches!(mode, InventoryMode::Plan) {
            let metadata = path.symlink_metadata()?;
            if !metadata.is_file() || metadata.len() != expected.bytes {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "generation payload changed type or size: {}",
                    path.display()
                )));
            }
        } else {
            expected.require_current(
                fence,
                format_args!(
                    "generation payload differs from its expected bytes: {}",
                    path.display()
                ),
            )?;
        }
        Ok(expected.with_kind("GENERATION_FILE"))
    } else {
        ManifestArtifact::snapshot_checked("GENERATION_FILE", path, fence)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn seal_protects_private_files_and_refuses_writable_aliases() -> Result<()> {
        let workspace = tempfile::tempdir()?;
        let root = workspace.path().join("payload");
        fs::create_dir(&root)?;
        let anchor = PayloadDirectory::open(&root)?;
        let source = workspace.path().join("outside");
        let output = root.join("output");
        fs::write(&source, b"original")?;
        let writable = fs::metadata(&source)?.permissions();
        fs::hard_link(&source, &output)?;
        assert!(
            collect_payload(
                &root,
                InventoryMode::Seal(&anchor),
                None,
                &[],
                &Fence::never()
            )
            .is_err()
        );
        assert!(!fs::metadata(&source)?.permissions().readonly());
        fs::remove_file(&output)?;
        fs::write(&output, b"original")?;

        let sealed = collect_payload(
            &root,
            InventoryMode::Seal(&anchor),
            None,
            &[],
            &Fence::never(),
        )?;
        assert!(fs::metadata(&output)?.permissions().readonly());
        assert_eq!(
            collect_payload(
                &root,
                InventoryMode::Commit(&anchor),
                None,
                &sealed,
                &Fence::never()
            )?,
            sealed
        );
        fs::set_permissions(&output, writable)?;
        assert!(
            collect_payload(
                &root,
                InventoryMode::Commit(&anchor),
                None,
                &sealed,
                &Fence::never()
            )
            .is_err()
        );
        fs::write(&output, b"replaced")?;
        assert!(!sealed[0].matches_file()?);
        assert_eq!(fs::read(&source)?, b"original");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn permission_changes_cannot_follow_an_aliased_directory() -> Result<()> {
        let workspace = tempfile::tempdir()?;
        let root = workspace.path().join("payload");
        fs::create_dir(&root)?;
        let outside = workspace.path().join("outside");
        fs::create_dir(&outside)?;
        let file = outside.join("file");
        fs::write(&file, b"keep")?;
        let anchor = PayloadDirectory::open(&root)?;
        let through = root.join("nested");
        std::os::unix::fs::symlink(&outside, &through)?;
        assert!(
            anchor
                .protect_file(&root, &through.join("file"), &Fence::never())
                .is_err()
        );
        assert!(!fs::metadata(&file)?.permissions().readonly());
        fs::rename(&root, workspace.path().join("displaced"))?;
        fs::create_dir(&root)?;
        assert!(anchor.verify(&root).is_err());
        assert!(!fs::metadata(&file)?.permissions().readonly());
        Ok(())
    }

    #[test]
    fn expected_digests_verify_bytes_and_keep_complete_coverage() -> Result<()> {
        use crate::error::condition;

        let directory = tempfile::tempdir()?;
        let path = directory.path().join("expected");
        std::fs::write(&path, b"known")?;
        std::fs::write(directory.path().join("metadata"), b"other")?;
        let expected = [ManifestArtifact::snapshot("KNOWN", &path)?];
        let inventory = collect_payload(
            directory.path(),
            InventoryMode::Inspect,
            None,
            &expected,
            &Fence::never(),
        )?;
        assert_eq!(inventory.len(), 2);
        assert_eq!(inventory[0].checksum, expected[0].checksum);
        assert_eq!(inventory[0].kind, "GENERATION_FILE");

        std::fs::write(&path, b"wrong")?;
        assert_eq!(
            collect_payload(
                directory.path(),
                InventoryMode::Plan,
                None,
                &expected,
                &Fence::never(),
            )?,
            inventory
        );
        let verify = |files: &[ManifestArtifact]| {
            collect_payload(
                directory.path(),
                InventoryMode::Inspect,
                None,
                files,
                &Fence::never(),
            )
        };
        let error = verify(&expected).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        let disagreeing = ManifestArtifact::snapshot("KNOWN", &path)?;
        let error = verify(&[expected[0].clone(), disagreeing]).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        std::fs::write(&path, b"larger")?;
        assert!(
            collect_payload(
                directory.path(),
                InventoryMode::Plan,
                None,
                &expected,
                &Fence::never(),
            )
            .is_err()
        );
        std::fs::remove_file(path)?;
        let error = verify(&expected).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        Ok(())
    }
}
