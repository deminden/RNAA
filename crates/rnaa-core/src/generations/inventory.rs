//! Complete payload coverage with bounded traversal when inspection is admitted.
use super::GenerationInspectionLimits;
use crate::{Database, ManifestArtifact};
use anyhow::{Result, bail};
use std::{fs::File, path::Path};

impl Database {
    pub(super) fn payload_inventory(
        &self,
        root: &Path,
        flush: bool,
    ) -> Result<Vec<ManifestArtifact>> {
        collect_payload(root, flush, self.inspection_limits, &|| self.check_job())
    }
}

pub(super) fn collect_payload(
    root: &Path,
    flush: bool,
    limits: Option<GenerationInspectionLimits>,
    check: &impl Fn() -> Result<()>,
) -> Result<Vec<ManifestArtifact>> {
    let mut files = Vec::new();
    let mut encoded = 2_u64;
    // Postorder lets us sync each directory after its descendants without
    // retaining a second, potentially large collection of directory paths.
    let mut walk = walkdir::WalkDir::new(root)
        .follow_links(false)
        .follow_root_links(false)
        .contents_first(true);
    if let Some(limits) = limits {
        // Keep every allowed ancestor open. Otherwise WalkDir buffers remaining
        // siblings when its descriptor limit forces an ancestor to close.
        walk = walk
            .max_open(limits.max_tree_depth + 2)
            .max_depth(limits.max_tree_depth + 1);
    }
    for (index, entry) in walk.into_iter().enumerate() {
        check()?;
        let entry = entry?;
        if let Some(limits) = limits
            && (index as u64 >= limits.max_tree_entries || entry.depth() > limits.max_tree_depth)
        {
            bail!("generation tree exceeds its admitted inspection entry/depth limit");
        }
        if entry.file_type().is_symlink() {
            bail!(
                "generation cannot contain symlinks: {}",
                entry.path().display()
            );
        }
        if entry.file_type().is_file() {
            if flush {
                File::open(entry.path())?.sync_all()?;
                check()?;
            }
            let file = ManifestArtifact::snapshot_checked("GENERATION_FILE", entry.path(), check)?;
            if let Some(limits) = limits {
                encoded = encoded
                    .checked_add(crate::util::json_size_checked(&file, check)?)
                    .and_then(|n| n.checked_add(u64::from(!files.is_empty())))
                    .ok_or_else(|| anyhow::anyhow!("generation inventory size overflow"))?;
                if encoded > limits.max_json_bytes {
                    bail!("generation inventory exceeds its admitted encoded-byte limit");
                }
            }
            files.push(file);
        } else if entry.file_type().is_dir() {
            if flush {
                File::open(entry.path())?.sync_all()?;
                check()?;
            }
        } else {
            bail!("generation can contain only regular files and directories");
        }
    }
    check()?;
    files.sort_by(|a, b| a.path.cmp(&b.path));
    check()?;
    Ok(files)
}
