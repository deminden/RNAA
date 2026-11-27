//! Byte-ownership fixtures; native CLI qualification separately checks numerical
//! formats and exports. These cases exercise the original sealed contract.
#![cfg(unix)]
#[path = "retained_views/admission.rs"]
mod admission;
#[path = "retained_views/history.rs"]
mod history;
#[path = "retained_views/inputs.rs"]
mod inputs;
#[path = "retained_views/metadata.rs"]
mod metadata;
#[path = "retained_views/publication.rs"]
mod publication;
#[path = "retained_views/recovery.rs"]
mod recovery;
#[path = "retained_views/references.rs"]
mod references;
#[path = "retained_views/support.rs"]
mod support;

use rnaa_storage::generations::RetainedViewReport;
use std::collections::BTreeMap;
use support::{GcOptions, MetadataExt, PathBuf, Result, SharedStore, fs};

type PrivateFile = (rnaa_runtime::file_identity::InodeIdentity, Vec<u8>);

fn private_files(paths: &[PathBuf]) -> Result<Vec<PrivateFile>> {
    paths
        .iter()
        .map(|path| {
            let meta = path.metadata()?;
            Ok((
                rnaa_runtime::file_identity::InodeIdentity::of(&meta),
                fs::read(path)?,
            ))
        })
        .collect()
}

#[track_caller]
fn assert_owned_blobs_survive(store: &SharedStore, options: GcOptions) -> Result<()> {
    let report = store.gc(options)?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert!(
        report
            .entries
            .iter()
            .all(|entry| entry.action == "held_owned")
    );
    Ok(())
}

fn verified_views(report: &RetainedViewReport) -> Result<BTreeMap<String, (u64, u64)>> {
    let mut identities = BTreeMap::new();
    for entry in &report.entries {
        let local = fs::symlink_metadata(&entry.path)?;
        let global = entry.shared_path.symlink_metadata()?;
        assert!(local.is_file() && global.is_file());
        assert!(local.permissions().readonly() && global.permissions().readonly());
        assert_eq!((local.nlink(), global.nlink()), (1, 1));
        let identity = (local.dev(), local.ino());
        assert_ne!(identity, (global.dev(), global.ino()));
        assert_eq!(fs::read(&entry.path)?, fs::read(&entry.shared_path)?);
        assert!(identities.insert(entry.path.clone(), identity).is_none());
    }
    Ok(identities)
}

fn verify_reused_views(
    report: &RetainedViewReport,
    mut identities: BTreeMap<String, (u64, u64)>,
) -> Result<()> {
    assert_eq!(report.entries.len(), identities.len());
    for entry in &report.entries {
        assert_eq!(entry.action, "already_shared");
        let meta = fs::symlink_metadata(&entry.path)?;
        assert_eq!(
            Some((meta.dev(), meta.ino())),
            identities.remove(&entry.path)
        );
    }
    Ok(())
}
