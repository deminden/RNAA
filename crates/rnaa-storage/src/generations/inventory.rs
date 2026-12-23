//! Complete payload coverage with bounded traversal when inspection is admitted.
use super::GenerationInspectionLimits;
use crate::error::Condition;
use crate::{Fence, ManifestArtifact};
use anyhow::{Context, Result, bail};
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
    Seal {
        directory: &'a PayloadDirectory,
        defer_digests: bool,
    },
}

#[derive(Clone, Copy)]
pub(super) enum PayloadCheck<'a> {
    Sealed(
        &'a PayloadDirectory,
        &'a [crate::manifest::ArchiveReference<'a>],
    ),
    /// An interrupted purge may already have removed some recorded files.
    Retired { partial: bool },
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

pub(super) fn collect_payload<'a>(
    root: &Path,
    mode: InventoryMode<'_>,
    limits: Option<GenerationInspectionLimits>,
    expected: impl IntoIterator<Item = &'a ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    if let InventoryMode::Seal { directory, .. } = mode {
        directory.verify(root)?;
    }
    let require_witnesses = matches!(
        mode,
        InventoryMode::Seal {
            defer_digests: true,
            ..
        }
    );
    let mut witnesses = index_witnesses(
        expected,
        require_witnesses || matches!(mode, InventoryMode::Inspect),
    )?;
    let mut files = Vec::new();
    let mut encoded = 2_u64;
    // Postorder syncs directories after their descendants without keeping
    // a second collection of directory paths.
    for entry in payload_entries(root, true, limits, fence) {
        let entry = entry?;
        if entry.file_type().is_file() {
            let witness = witnesses.remove(entry.path());
            if require_witnesses && witness.is_none() {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "unexpected file in generation payload: {}",
                    entry.path().display()
                )));
            }
            let file = inspect_payload_file(root, entry.path(), mode, witness, fence)?;
            charge_json(&mut encoded, &file, limits, fence)?;
            files.push(file);
        } else if matches!(mode, InventoryMode::Seal { .. }) {
            crate::filesystem::sync_ordered(&File::open(entry.path())?)?;
            fence.poll()?;
        }
    }
    if (require_witnesses || matches!(mode, InventoryMode::Inspect))
        && let Some((path, _)) = witnesses.first_key_value()
    {
        return Err(missing_file(path));
    }
    fence.poll()?;
    if let InventoryMode::Seal { directory, .. } = mode {
        directory.verify(root)?;
    }
    files.sort_by(|a, b| a.path.cmp(&b.path));
    fence.poll()?;
    Ok(files)
}

pub(super) fn has_nonempty_output(
    files: &[ManifestArtifact],
    path: &Path,
    fence: &Fence<'_>,
) -> Result<bool> {
    // collect_payload sorts by the serialized path. Normal producer names
    // match it verbatim, but explicit requirements can use redundant separators.
    if let Some(file) = path.to_str().and_then(|name| file_by_path(files, name)) {
        return Ok(file.bytes > 0);
    }
    for file in files {
        fence.poll()?;
        if file.bytes > 0 && Path::new(&file.path) == path {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(super) fn file_by_path<'a>(
    files: &'a [ManifestArtifact],
    path: &str,
) -> Option<&'a ManifestArtifact> {
    file_index(files, path).map(|index| &files[index])
}

fn file_index(files: &[ManifestArtifact], path: &str) -> Option<usize> {
    files
        .binary_search_by_key(&path, |file| file.path.as_str())
        .ok()
}

/// Track observed files by index in the sorted seal or retirement inventory.
pub(super) struct PayloadInventory<'a, Entry = ManifestArtifact> {
    files: &'a [Entry],
    seen: Vec<bool>,
}

impl<'a, Entry> PayloadInventory<'a, Entry> {
    pub fn new(files: &'a [Entry]) -> Self {
        Self {
            files,
            seen: vec![false; files.len()],
        }
    }

    pub fn observe_by(
        &mut self,
        compare: impl FnMut(&Entry) -> std::cmp::Ordering,
    ) -> Option<&'a Entry> {
        let index = self.files.binary_search_by(compare).ok()?;
        (!std::mem::replace(&mut self.seen[index], true)).then(|| &self.files[index])
    }

    pub fn by_presence(&self, present: bool) -> impl Iterator<Item = &'a Entry> {
        self.files
            .iter()
            .zip(&self.seen)
            .filter_map(move |(file, &seen)| (seen == present).then_some(file))
    }
}

impl<'a> PayloadInventory<'a> {
    pub fn observe(&mut self, path: &Path) -> Option<&'a ManifestArtifact> {
        let path = path.to_str()?;
        self.observe_by(|file| file.path.as_str().cmp(path))
    }

    pub fn present_file(&self, path: &str) -> Option<&'a ManifestArtifact> {
        let index = file_index(self.files, path)?;
        self.seen[index].then(|| &self.files[index])
    }
}

fn inspect_payload_file(
    root: &Path,
    path: &Path,
    mode: InventoryMode<'_>,
    expected: Option<&ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    if let InventoryMode::Seal { directory, .. } = mode {
        crate::filesystem::sync_ordered(&directory.protect_file(root, path, fence)?)?;
        fence.poll()?;
    }
    let Some(expected) = expected else {
        return ManifestArtifact::snapshot_checked("GENERATION_FILE", path, fence);
    };
    if matches!(
        mode,
        InventoryMode::Plan
            | InventoryMode::Seal {
                defer_digests: true,
                ..
            }
    ) {
        let metadata = path.symlink_metadata()?;
        if !metadata.is_file() || metadata.len() != expected.bytes {
            return Err(Condition::InputChanged.with_message(format_args!(
                "generation payload changed type or size: {}",
                path.display()
            )));
        }
    } else {
        require_payload_file(expected, fence)?;
    }
    Ok(expected.with_kind("GENERATION_FILE"))
}

fn require_payload_file(expected: &ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
    expected.require_current(
        fence,
        format_args!(
            "generation payload differs from its expected bytes: {}",
            expected.path
        ),
    )
}

fn require_published_file(
    expected: &ManifestArtifact,
    check: PayloadCheck<'_>,
    fence: &Fence<'_>,
) -> Result<()> {
    if let PayloadCheck::Sealed(_, archives) = check {
        for archive in archives {
            if let Some(matches) = archive.matches(expected, fence)? {
                if matches {
                    return Ok(());
                }
                return Err(Condition::InputChanged.with_message(format_args!(
                    "generation archive differs from its private transfer: {}",
                    expected.path
                )));
            }
        }
    }
    require_payload_file(expected, fence)
}

fn index_witnesses<'a>(
    expected: impl IntoIterator<Item = &'a ManifestArtifact>,
    reject_conflicts: bool,
) -> Result<BTreeMap<&'a Path, &'a ManifestArtifact>> {
    let mut witnesses = BTreeMap::new();
    for file in expected {
        if let Some(prior) = witnesses.insert(Path::new(&file.path), file)
            && reject_conflicts
            && !prior.same_content(file)
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "generation payload witnesses disagree: {}",
                file.path
            )));
        }
    }
    Ok(witnesses)
}

fn missing_file(path: &Path) -> anyhow::Error {
    Condition::InputChanged.with_message(format_args!(
        "expected file is absent from generation payload: {}",
        path.display()
    ))
}

fn charge_json(
    encoded: &mut u64,
    file: &ManifestArtifact,
    limits: Option<GenerationInspectionLimits>,
    fence: &Fence<'_>,
) -> Result<()> {
    if let Some(limits) = limits {
        *encoded = encoded
            .checked_add(crate::util::json_size_checked(file, fence)?)
            .and_then(|n| n.checked_add(u64::from(*encoded != 2)))
            .context("generation inventory size overflow")?;
        if *encoded > limits.max_json_bytes {
            return Err(Condition::ResourceRefused
                .with_message("generation inventory exceeds its admitted encoded-byte limit"));
        }
    }
    Ok(())
}

/// Verify bytes against the strictly sorted inventory of a seal or retirement receipt.
pub(super) fn verify_payload(
    root: &Path,
    check: PayloadCheck<'_>,
    limits: Option<GenerationInspectionLimits>,
    expected: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<()> {
    if let PayloadCheck::Sealed(directory, _) = check {
        directory.verify(root)?;
    }
    let mut inventory = PayloadInventory::new(expected);
    let mut unexpected = None;
    let mut encoded = 2;
    for entry in payload_entries(root, true, limits, fence) {
        let entry = entry?;
        if entry.file_type().is_file() {
            let path = entry.path();
            let Some(witness) = inventory.observe(path) else {
                // Finish the bounded walk to check the tree budget without hashing extra files.
                unexpected.get_or_insert_with(|| entry.into_path());
                continue;
            };
            #[cfg(unix)]
            if matches!(check, PayloadCheck::Sealed(..)) {
                anyhow::ensure!(
                    path.symlink_metadata()?.permissions().readonly(),
                    "sealed generation payload became writable: {}",
                    path.display()
                );
            }
            require_published_file(witness, check, fence)?;
            // Renaming to trash changes the encoded paths. The original seal
            // already carries an admitted inventory for the commit check.
            if matches!(check, PayloadCheck::Retired { .. }) {
                charge_json(&mut encoded, witness, limits, fence)?;
            }
        }
    }
    if let Some(path) = unexpected {
        return Err(Condition::InputChanged.with_message(format_args!(
            "unexpected file in generation payload: {}",
            path.display()
        )));
    }
    if !matches!(check, PayloadCheck::Retired { partial: true })
        && let Some(file) = inventory.by_presence(false).next()
    {
        return Err(missing_file(Path::new(&file.path)));
    }
    if let PayloadCheck::Sealed(directory, _) = check {
        directory.verify(root)?;
    }
    fence.poll()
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
                InventoryMode::Seal {
                    directory: &anchor,
                    defer_digests: false
                },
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
            InventoryMode::Seal {
                directory: &anchor,
                defer_digests: false,
            },
            None,
            &[],
            &Fence::never(),
        )?;
        assert!(fs::metadata(&output)?.permissions().readonly());
        let verify = || {
            verify_payload(
                &root,
                PayloadCheck::Sealed(&anchor, &[]),
                None,
                &sealed,
                &Fence::never(),
            )
        };
        verify()?;
        let extra = root.join("unexpected");
        fs::write(&extra, b"outside the seal")?;
        assert_eq!(
            crate::error::condition(&verify().unwrap_err()),
            Some(Condition::InputChanged)
        );
        fs::remove_file(extra)?;
        let readonly = fs::metadata(&output)?.permissions();
        fs::set_permissions(&output, writable)?;
        assert!(verify().is_err());
        fs::write(&output, b"replaced")?;
        fs::set_permissions(&output, readonly)?;
        assert_eq!(
            crate::error::condition(&verify().unwrap_err()),
            Some(Condition::InputChanged)
        );
        fs::remove_file(&output)?;
        assert_eq!(
            crate::error::condition(&verify().unwrap_err()),
            Some(Condition::InputChanged)
        );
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
