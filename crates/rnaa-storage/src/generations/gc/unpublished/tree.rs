//! Whole-container observations include unsealed files and empty directories.
use super::super::super::inventory::payload_entries;
use super::*;
use crate::Fence;
use std::fs::File;

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct TreeEntry {
    pub path: PathBuf,
    pub directory: bool,
    pub bytes: u64,
    pub sha256: Option<String>,
}
pub(super) fn observe(root: &Path, flush: bool) -> Result<Vec<TreeEntry>> {
    let mut entries = Vec::new();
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
            entries.push(TreeEntry {
                path: entry.path().strip_prefix(root)?.into(),
                directory: metadata.is_dir(),
                bytes: if metadata.is_dir() { 0 } else { metadata.len() },
                sha256: if metadata.is_file() {
                    Some(compute_sha256(entry.path())?)
                } else {
                    None
                },
            });
        }
    }
    entries.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(entries)
}
pub(super) fn verify(root: &Path, expected: &[TreeEntry], partial: bool) -> Result<()> {
    let actual = observe(root, false)?;
    if if partial {
        !cleanup_paths::inventory_contains(expected, &actual)
    } else {
        actual != expected
    } {
        bail!("unpublished container changed from its trash receipt");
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
