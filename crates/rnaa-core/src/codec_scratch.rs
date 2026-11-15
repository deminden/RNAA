//! Durable ownership of disposable codec output. These records authorize only
//! diagnostic cleanup, never adoption of scientific results or unknown files.
mod io;
mod maintenance;
#[cfg(test)]
mod tests;

use crate::resources::{DiskRequest, ResourceRequest, ResourceReservation};
use anyhow::{Context, Result, bail};
use io::{Identity, Namespace};
pub use maintenance::{ScratchCleanupOptions, ScratchEntry, ScratchMaintenancePlan, ScratchReport};
use serde::{Deserialize, Serialize};
use std::{
    cell::RefCell,
    fs::File,
    path::{Path, PathBuf},
};

pub const NAMESPACE: &str = ".rnaa_codec_scratch";
pub const JOURNAL_BYTES: u64 = 256 * 1024;
const RECORD_BYTES: u64 = 64 * 1024;
const MEMORY: u64 = 64 * 1024 * 1024;

/// Managed diagnostic payloads cannot acquire scientific input authority,
/// including through aliases. Raw format readers remain available for diagnosis.
pub fn ensure_scientific_source(path: &Path) -> Result<()> {
    fn diagnostic(path: &Path) -> bool {
        let mut parts = path.components().peekable();
        while let Some(part) = parts.next() {
            if part.as_os_str() == NAMESPACE
                && parts
                    .peek()
                    .is_some_and(|next| matches!(next.as_os_str().to_str(), Some("live" | "trash")))
            {
                return true;
            }
        }
        false
    }
    if diagnostic(path) {
        bail!(
            "codec scratch is diagnostic data; retry conversion before selecting a scientific input"
        );
    }
    match std::fs::canonicalize(path) {
        Ok(canonical) if diagnostic(&canonical) => {
            bail!("codec scratch aliases cannot become scientific inputs; retry conversion")
        }
        Ok(_) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e.into()),
    }
}

/// Capture before capacity admission. A changed alias, mount, project root or
/// staging inode cannot redirect an already promised scratch write.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScratchDestination {
    project: PathBuf,
    project_identity: Identity,
    requested: PathBuf,
    staging: PathBuf,
    staging_identity: Identity,
}
impl ScratchDestination {
    pub fn capture(project: &Path, staging: &Path) -> Result<Self> {
        let root = std::fs::canonicalize(project)?;
        let canonical = std::fs::canonicalize(staging)?;
        Ok(Self {
            project_identity: Identity::capture(&root, true)?,
            project: root,
            requested: staging.into(),
            staging_identity: Identity::capture(&canonical, true)?,
            staging: canonical,
        })
    }
    pub fn validate(&self) -> Result<()> {
        if std::fs::canonicalize(&self.requested)? != self.staging
            || Identity::capture(&self.staging, true)? != self.staging_identity
            || Identity::capture(&self.project, true)? != self.project_identity
        {
            bail!("codec scratch destination changed after capture");
        }
        Ok(())
    }
    pub fn request(&self, maximum_output: u64) -> Result<ResourceRequest> {
        self.validate()?;
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: MEMORY,
            disks: vec![DiskRequest {
                path: self.staging.clone(),
                bytes: maximum_output
                    .checked_add(JOURNAL_BYTES)
                    .context("codec scratch disk overflow")?,
            }],
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Payload {
    identity: Identity,
    bytes: u64,
    sha256: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum State {
    Prepared,
    Writing,
    Discarding,
    Discarded,
    Trashing,
    Trashed,
    Restoring,
    Abandoned,
    Purging,
    Purged,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Record {
    schema_version: u32,
    namespace_id: String,
    operation_id: String,
    project_root: PathBuf,
    project_identity: Identity,
    attempt_id: String,
    stage: String,
    purpose: String,
    maximum_output: u64,
    state: State,
    directory: Option<Identity>,
    file: Option<Identity>,
    payload: Option<Payload>,
    trashed_at_ms: Option<i64>,
    purge_after_ms: Option<i64>,
}

/// The actual work claim and shared namespace exclusion outlive every payload
/// write. The file identity is journaled and flushed before its first header.
pub struct CodecScratch<'a> {
    namespace: Namespace,
    record: RefCell<Record>,
    path: PathBuf,
    _lock: File,
    _work: &'a ResourceReservation,
}
impl<'a> CodecScratch<'a> {
    pub fn create(
        destination: &ScratchDestination,
        maximum_output: u64,
        work: &'a ResourceReservation,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        check()?;
        destination.validate()?;
        let request = destination.request(maximum_output)?;
        let snapshot = work.snapshot();
        if snapshot.owner.attempt_id.len() + snapshot.owner.stage.len() > 4096 {
            bail!("codec scratch owner exceeds its metadata envelope");
        }
        if snapshot.requested.cpu_threads < 1 || snapshot.requested.memory_bytes < MEMORY {
            bail!("codec scratch requires admitted CPU and complete metadata memory");
        }
        if snapshot.owner.project_root != destination.project {
            bail!("codec scratch belongs to another admitted project");
        }
        crate::resources::validate_disk_destinations(&snapshot.requested.disks, &request.disks)?;
        let (namespace, lock) = Namespace::create(&destination.staging)?;
        destination.validate()?;
        namespace.validate_destination(destination)?;
        check()?;
        let root = destination.project.clone();
        let mut record = Record {
            schema_version: 1,
            namespace_id: namespace.header.namespace_id.clone(),
            operation_id: uuid::Uuid::new_v4().to_string(),
            project_identity: Identity::capture(&root, true)?,
            project_root: root,
            attempt_id: snapshot.owner.attempt_id.clone(),
            stage: snapshot.owner.stage.clone(),
            purpose: "retained-text-to-hdf5-v1".into(),
            maximum_output,
            state: State::Prepared,
            directory: None,
            file: None,
            payload: None,
            trashed_at_ms: None,
            purge_after_ms: None,
        };
        namespace.write(&record)?;
        let path = namespace.live(&record);
        io::create_directory(&path)?;
        record.directory = Some(Identity::capture(&path, true)?);
        namespace.validate_payload_device(record.directory.unwrap())?;
        record.state = State::Writing;
        namespace.write(&record)?;
        let value = Self {
            namespace,
            record: RefCell::new(record),
            path,
            _lock: lock,
            _work: work,
        };
        check()?;
        Ok(value)
    }
    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn operation_id(&self) -> String {
        self.record.borrow().operation_id.clone()
    }
    pub fn created(&self, file: &File) -> Result<()> {
        self.verify_record()?;
        self.validate()?;
        let metadata = file.metadata()?;
        let identity = Identity::from_metadata(&metadata, false)?;
        self.namespace.validate_payload_device(identity)?;
        io::private(&metadata)?;
        if metadata.len() != 0
            || identity != Identity::capture(&self.path.join("values.h5"), false)?
        {
            bail!("codec output must be authenticated before its first byte");
        }
        let mut record = self.record.borrow_mut();
        if record.file.is_some() {
            bail!("codec output identity already registered");
        }
        file.sync_all()?;
        io::sync_directory(&self.path)?;
        record.file = Some(identity);
        self.namespace.write(&record)
    }
    pub fn validate(&self) -> Result<()> {
        self.namespace.check_active()?;
        let record = self.record.borrow();
        if Identity::capture(&record.project_root, true)? != record.project_identity {
            bail!("codec scratch project changed");
        }
        let directory = self.path.symlink_metadata()?;
        if Some(Identity::from_metadata(&directory, true)?) != record.directory {
            bail!("codec scratch directory identity changed");
        }
        io::private(&directory)?;
        if let Some(identity) = record.file {
            let metadata = self.path.join("values.h5").symlink_metadata()?;
            if Identity::from_metadata(&metadata, false)? != identity {
                bail!("codec scratch output inode changed");
            }
            io::private(&metadata)?;
        }
        Ok(())
    }
    pub fn verify_journal(&self) -> Result<()> {
        self.verify_record()?;
        self.namespace
            .verify_directory(&self.record.borrow(), false, false)?;
        Ok(())
    }
    fn verify_record(&self) -> Result<()> {
        let record = self.record.borrow();
        if self.namespace.read(&record.operation_id)? != *record {
            bail!("codec scratch ownership journal changed");
        }
        Ok(())
    }
    fn discard(&self) -> Result<()> {
        self.verify_journal()?;
        self.validate()?;
        let mut record = self.record.borrow_mut();
        record.state = State::Discarding;
        self.namespace.write(&record)?;
        self.namespace
            .remove_owned(&record, false, false, &|| Ok(()))?;
        record.state = State::Discarded;
        self.namespace.write(&record)
    }
}
impl Drop for CodecScratch<'_> {
    fn drop(&mut self) {
        // On an unexpected entry, hardlink, substituted inode or corrupt journal,
        // leave all evidence. Explicit maintenance reports the reason later.
        let _ = self.discard();
    }
}
