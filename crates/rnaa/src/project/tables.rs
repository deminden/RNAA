//! Metadata tables: the project keeps a copy of each and follows the file of the user.
use anyhow::{Result, anyhow};
use rnaa_ingest::resolver::check_metadata_table;
use rnaa_storage::{
    Database, ManifestArtifact, config::MetadataMergeStrategy, model::MetadataOverrideRecord,
    paths::ProjectPaths, util::sanitize_basename,
};
use std::{fs, path::Path};

/// Copy a table into the project. Returns whether it replaces an earlier version.
pub(super) fn add(
    paths: &ProjectPaths,
    db: &Database,
    table: &Path,
    strategy: MetadataMergeStrategy,
) -> Result<bool> {
    let file_name = table
        .file_name()
        .and_then(|value| value.to_str())
        .ok_or_else(|| anyhow!("invalid metadata file name {}", table.display()))?;
    let observed = ManifestArtifact::snapshot("METADATA_OVERRIDE", table)?;
    let mut staged = tempfile::Builder::new()
        .prefix("override-")
        .suffix(&format!("-{}", sanitize_basename(file_name)))
        .tempfile_in(&paths.overrides_dir)?;
    observed.copy_into(staged.as_file_mut(), &db.job_fence())?;
    staged.as_file().sync_all()?;
    let (_file, dest) = staged.keep()?;
    #[cfg(unix)]
    fs::File::open(&paths.overrides_dir)?.sync_all()?;
    // The same file again is a new version of it, not one more table.
    let source = std::path::absolute(table)?;
    let earlier = db.replace_metadata_override(&source, &dest, strategy, |known| {
        std::path::absolute(known).is_ok_and(|known| known == source)
    })?;
    Ok(earlier > 0)
}

/// Tables that were edited since the project took them. A file that is gone is no change.
pub(crate) fn edited(db: &Database) -> Result<Vec<MetadataOverrideRecord>> {
    let mut tables = db.list_metadata_overrides()?;
    tables.retain(|table| {
        let ours = fs::read(&table.stored_path);
        let theirs = fs::read(&table.source_path);
        matches!((ours, theirs), (Ok(ours), Ok(theirs)) if ours != theirs)
    });
    Ok(tables)
}

/// Take the edited tables, so that their filters and conditions hold for this command.
pub(super) fn follow(paths: &ProjectPaths, db: &Database) -> Result<()> {
    for table in edited(db)? {
        let source = Path::new(&table.source_path);
        let taken = check_metadata_table(source)
            .and_then(|()| add(paths, db, source, table.merge_strategy));
        match taken {
            Ok(_) => eprintln!(
                "note: {} was edited since the project took it; the new version is used",
                source.display()
            ),
            // It may be half written.
            Err(error) => eprintln!(
                "warning: {} was edited since the project took it, but cannot be used, so the earlier version stays: {error:#}",
                source.display()
            ),
        }
    }
    Ok(())
}
