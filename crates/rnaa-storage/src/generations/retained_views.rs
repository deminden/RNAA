//! Explicit byte-preserving migration of immutable retained generation payloads.
use super::*;
use crate::{
    Fence,
    shared_store::{SharedStore, ViewMethod, ViewPolicy},
    util::sha256_hex as digest,
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};
pub(crate) mod catalog;
mod execution;
mod planning;
use catalog::{Association, Descriptor, ViewIdentity};
use planning::Candidate;

// Typed seals and registries are decoded one generation at a time.
// The margin also covers decoded candidates, owner locks, and the report.
pub(crate) const METADATA_MEMORY_FACTOR: u64 = 8;

#[derive(Debug, Serialize)]
pub struct RetainedViewEntry {
    pub generation_id: String,
    pub path: String,
    pub role: String,
    pub sha256: String,
    pub blob_id: String,
    pub shared_path: PathBuf,
    pub bytes: u64,
    pub action: String,
    pub method: Option<ViewMethod>,
}
#[derive(Debug, Serialize)]
pub struct RetainedViewReport {
    pub schema_version: u32,
    pub applied: bool,
    pub busy: bool,
    pub shared_root: PathBuf,
    pub entries: Vec<RetainedViewEntry>,
    pub skipped_generations: BTreeMap<String, String>,
    pub skipped_files: BTreeMap<String, String>,
}
pub struct AdmittedViewMigration {
    report: RetainedViewReport,
    _work: Option<crate::resources::ResourceReservation>,
}
impl AdmittedViewMigration {
    pub fn report(&self) -> &RetainedViewReport {
        &self.report
    }
}

pub(crate) fn check_intent(
    db: &Database,
    source: &Path,
    shared_root: &Path,
    hash: &str,
    bytes: u64,
) -> Result<Descriptor> {
    let association = db
        .read(|conn| {
            catalog::load_bounded(
                conn,
                db.path(),
                db.project_id(),
                None,
                source
                    .to_str()
                    .context("retained source path is not UTF-8")?,
                metadata_limit(db)?,
            )
        })?
        .context("retained-view replacement has no durable intent")?;
    let descriptor = association.descriptor;
    if descriptor.shared_root != shared_root
        || descriptor.file.checksum != hash
        || descriptor.file.bytes != bytes
    {
        bail!("retained-view intent differs from its shared publication");
    }
    if let Some(reason) = retirement_reason(db, &descriptor.generation_id)? {
        bail!("{reason}");
    }
    Ok(descriptor)
}

fn retirement_reason(db: &Database, id: &str) -> Result<Option<&'static str>> {
    db.read(|conn| Ok(conn.query_row(
        "SELECT state FROM generation_retirements WHERE project_id=?1 AND generation_id=?2",
        params![db.project_id(),id], |row| {
            // A bounded scalar comparison; never clone substituted catalog text.
            match row.get_ref(0)?.as_str().map_err(|_|rusqlite::Error::InvalidQuery)? {
                "PURGED"=>Ok("generation payload was permanently purged; it cannot be restored or migrated"),
                "TRASHED"=>Ok("restore retired generation before migrating views"),
                "TRASHING"|"RESTORING"|"PURGING"=>Ok("finish pending generation retirement before migrating views"),
                _=>Err(rusqlite::Error::InvalidQuery),
            }
        }).optional()?))
}

pub(crate) fn metadata_limit(db: &Database) -> Result<usize> {
    db.inspection_limits
        .map(|l| usize::try_from(l.max_json_bytes))
        .transpose()
        .map(|l| l.unwrap_or(catalog::MAX_OWNER_DOCUMENT))
        .context("retained metadata limit exceeds address space")
}
