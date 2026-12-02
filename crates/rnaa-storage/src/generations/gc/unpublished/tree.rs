//! Whole-container observations include unsealed files and empty directories.
use super::super::super::inventory::{PayloadInventory, payload_entries};
use super::*;
use crate::Fence;
use crate::manifest::matches_sha256_checked;
use std::fs::{File, Metadata};

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct TreeEntry {
    pub path: PathBuf,
    pub directory: bool,
    pub bytes: u64,
    pub sha256: Option<String>,
}
fn visit_tree(
    root: &Path,
    flush: bool,
    mut visit: impl FnMut(&Path, &Path, &Metadata) -> Result<()>,
) -> Result<()> {
    // A postorder walk flushes each directory after its descendants.
    for entry in payload_entries(root, true, None, &Fence::never()) {
        let entry = entry?;
        let metadata = entry.path().symlink_metadata()?;
        if metadata.file_type().is_symlink() || (!metadata.is_dir() && !metadata.is_file()) {
            bail!("unpublished cleanup requires real directories and regular files");
        }
        if flush {
            File::open(entry.path())?.sync_all()?;
        }
        if entry.depth() > 0 {
            visit(entry.path(), entry.path().strip_prefix(root)?, &metadata)?;
        }
    }
    Ok(())
}

pub(super) fn observe(root: &Path) -> Result<Vec<TreeEntry>> {
    let mut entries = Vec::new();
    visit_tree(root, false, |path, relative, metadata| {
        entries.push(TreeEntry {
            path: relative.into(),
            directory: metadata.is_dir(),
            bytes: if metadata.is_dir() { 0 } else { metadata.len() },
            sha256: metadata
                .is_file()
                .then(|| file_checksum::<Sha256>(path))
                .transpose()?,
        });
        Ok(())
    })?;
    entries.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(entries)
}

pub(super) enum Verification {
    Complete,
    Flush,
    Remaining,
}

pub(super) fn verify(root: &Path, expected: &[TreeEntry], mode: Verification) -> Result<()> {
    const CHANGED: &str = "unpublished container changed from its trash receipt";
    let remaining_allowed = matches!(mode, Verification::Remaining);
    let mut inventory = PayloadInventory::new(expected);
    visit_tree(
        root,
        matches!(mode, Verification::Flush),
        |path, relative, metadata| {
            let witness = inventory
                .observe_by(|entry| entry.path.as_path().cmp(relative))
                .context(CHANGED)?;
            if metadata.is_dir() != witness.directory {
                bail!(CHANGED);
            }
            if !witness.directory
                && !matches_sha256_checked(
                    path,
                    witness.sha256.as_deref().context(CHANGED)?,
                    Some(witness.bytes),
                    &Fence::never(),
                )?
            {
                return Err(crate::error::Condition::InputChanged.with_message(CHANGED));
            }
            Ok(())
        },
    )?;
    if !remaining_allowed && inventory.by_presence(false).next().is_some() {
        bail!(CHANGED);
    }
    Ok(())
}

pub(super) fn container(db: &Database, id: &str, trash: bool, create: bool) -> Result<PathBuf> {
    cleanup_paths::container(
        db,
        id,
        trash.then_some("trash/unpublished"),
        DirectoryMode::for_creation(create),
    )
}
