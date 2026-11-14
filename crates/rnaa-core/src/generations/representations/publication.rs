//! Durable, no-clobber publication under one admitted maintenance phase.
use super::*;
use crate::resources::DiskRequest;
use catalog::{Association, FileIdentity, PublishedRepresentation};
mod io;

const PUBLICATION_MEMORY: u64 = 2 * 1024 * 1024 + 64 * 1024;
const PUBLICATION_CATALOG_DISK: u64 = 16 * 1024 * 1024;

pub(super) fn verify_local_association(
    association: &Association,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if association.state != "COMMITTED" {
        bail!("representation publication is unfinished");
    }
    io::verify_committed(association, check)
}

impl RepresentationMetadataPlan {
    /// Add the complete persistent copy and metadata promises to the concrete
    /// codec's temporary input/output promises before admitting either operation.
    pub fn with_publication_work(
        self,
        mut codec: ResourceRequest,
        project: &Path,
        generation_directory: &Path,
        maximum_output: u64,
    ) -> Result<ResourceRequest> {
        codec.memory_bytes = codec
            .memory_bytes
            .checked_add(PUBLICATION_MEMORY)
            .context("representation publication memory overflow")?;
        codec.disks.push(DiskRequest {
            path: fs::canonicalize(generation_directory)?,
            bytes: maximum_output
                .checked_add(64 * 1024)
                .context("representation persistent staging size overflow")?,
        });
        codec.disks.push(DiskRequest {
            path: fs::canonicalize(project)?,
            bytes: PUBLICATION_CATALOG_DISK,
        });
        self.with_work(codec)
    }
}
fn validate_allowance(
    source: &RepresentationSource<'_>,
    codec: ResourceRequest,
    maximum: u64,
) -> Result<()> {
    let session = source.session;
    session.guard.validate(&session.db)?;
    let root = session
        .db
        .path()
        .parent()
        .context("representation project root missing")?;
    let needed = session.plan.with_publication_work(
        codec,
        root,
        source
            .proof
            .head
            .payload_path
            .parent()
            .context("representation generation container missing")?,
        maximum,
    )?;
    let actual = &session.guard.work().snapshot().requested;
    if actual.cpu_threads < needed.cpu_threads || actual.memory_bytes < needed.memory_bytes {
        bail!(
            "representation publication requires combined metadata, codec and persistent-copy capacity"
        );
    }
    crate::resources::validate_disk_destinations(&actual.disks, &needed.disks)
}
/// Trusted live codec output, including the allowance that still owns staging.
/// Implementations must independently verify semantic equality before construction,
/// retain that verified content and reauthenticate it here before publication.
/// Persisted provenance DTOs deliberately do not implement this capability.
///
/// ```compile_fail
/// use rnaa_core::generations::representations::{ConversionReceipt, RepresentationSource};
/// fn receipt_is_not_live_authority(source: &RepresentationSource<'_>, receipt: &ConversionReceipt) {
///     let _ = source.publish_verified(receipt, &|| Ok(()));
/// }
/// ```
pub trait VerifiedRepresentation {
    fn receipt(&self) -> &ConversionReceipt;
    fn work(&self) -> &ResourceReservation;
    fn request(&self) -> ResourceRequest;
    fn maximum_output_bytes(&self) -> u64;
    fn reauthenticate(&self, check: &dyn Fn() -> Result<()>) -> Result<()>;
}

impl RepresentationSource<'_> {
    pub fn publication_work_for(
        &self,
        codec: ResourceRequest,
        maximum_output: u64,
    ) -> Result<&ResourceReservation> {
        validate_allowance(self, codec, maximum_output)?;
        Ok(self.session.guard.work())
    }
    /// Publish only a live codec owner. A deserialized receipt cannot enter the
    /// durable handoff, and a different work claim cannot stand in for its owner.
    pub fn publish_verified(
        &self,
        codec: &impl VerifiedRepresentation,
        check: &impl Fn() -> Result<()>,
    ) -> Result<PublishedRepresentation> {
        let work = self.publication_work_for(codec.request(), codec.maximum_output_bytes())?;
        if !std::ptr::eq(work, codec.work()) {
            bail!("verified conversion and publication must retain the same complete allowance");
        }
        codec.reauthenticate(check)?;
        self.publish_conversion(
            codec.receipt(),
            codec.request(),
            codec.maximum_output_bytes(),
            check,
        )
    }

    /// Called by a concrete codec only after independent semantic verification.
    /// No capacity/blob wait occurs here; interruptions keep a durable owned intent.
    /// This publishes a local representation; global views have their own handoff.
    fn publish_conversion(
        &self,
        receipt: &ConversionReceipt,
        codec: ResourceRequest,
        maximum_output: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<PublishedRepresentation> {
        validate_allowance(self, codec, maximum_output)?;
        catalog::validate_conversion(&self.proof, receipt)?;
        if receipt.derived.bytes > maximum_output {
            bail!("representation exceeds its planned persistent output");
        }
        self.verify(check)?;
        io::verify_candidate(&receipt.derived, check)?;
        let executable = ManifestArtifact::snapshot_checked(
            "REPRESENTATION_CONVERTER_EXECUTABLE",
            &std::env::current_exe()?,
            check,
        )?;
        let key = catalog::encoder_key(receipt, &executable)?;
        let db = &self.session.db;
        let limit = usize::try_from(self.session.plan.metadata.limits.max_json_bytes)?;
        let existing = db.read(|conn| {
            catalog::find(conn, db.path(), db.project_id(), &self.proof, &key, limit)
        })?;
        let mut association = if let Some(existing) = existing {
            let mut expected = receipt.clone();
            expected.derived.path = existing.descriptor.conversion.derived.path.clone();
            if existing.descriptor.source != self.proof
                || existing.descriptor.conversion != expected
            {
                bail!("existing representation differs from its newly verified conversion");
            }
            existing
        } else {
            let operation_id = uuid::Uuid::new_v4().to_string();
            let mut conversion = receipt.clone();
            conversion.derived.path = self
                .proof
                .head
                .payload_path
                .parent()
                .context("representation generation container missing")?
                .join("representations")
                .join(&operation_id)
                .join("values.h5")
                .display()
                .to_string();
            let descriptor = PublishedRepresentation {
                schema_version: 1,
                operation_id,
                created_at: crate::util::now_rfc3339(),
                encoder_key: key,
                source: self.proof.clone(),
                conversion,
                executable,
            };
            let json = crate::util::serialize_json_checked(
                &descriptor,
                Some(catalog::MAX_DESCRIPTOR as u64),
                check,
            )?;
            let hash = catalog::digest(&json);
            db.write(|conn| {
                descriptor.validate(conn,db.path(),db.project_id(),limit)?;
                conn.execute("INSERT INTO generation_representations(project_id,generation_id,source_path,encoder_key,operation_id,descriptor_json,descriptor_sha256,state) VALUES (?1,?2,?3,?4,?5,?6,?7,'PREPARED')",params![db.project_id(),descriptor.source.head.generation_id,descriptor.source.source.path,descriptor.encoder_key,descriptor.operation_id,json,hash])?;
                Ok(())
            })?;
            Association {
                descriptor,
                digest: hash,
                state: "PREPARED".into(),
                directory: None,
                file: None,
            }
        };
        check()?;
        if association.state == "PREPARED" {
            let (directory, file) = io::create_owned(&association.descriptor)?;
            db.write(|conn| {
                let current=catalog::load(conn,db.path(),db.project_id(),&association.descriptor.operation_id,limit)?.context("representation intent disappeared")?;
                if current!=association {bail!("representation intent changed before writing");}
                let changed=conn.execute("UPDATE generation_representations SET state='WRITING',directory_identity_json=?1,file_identity_json=?2 WHERE project_id=?3 AND operation_id=?4 AND descriptor_sha256=?5 AND state='PREPARED'",params![serde_json::to_string(&directory)?,serde_json::to_string(&file)?,db.project_id(),association.descriptor.operation_id,association.digest])?;
                if changed!=1 {bail!("representation write ownership changed");}
                Ok(())
            })?;
            association.state = "WRITING".into();
            association.directory = Some(directory);
            association.file = Some(file);
            check()?;
        }
        if association.state == "WRITING" {
            io::complete(&association, &receipt.derived, &self.proof.source, check)?;
            self.verify(check)?;
            db.atomic(|tx| {
                let current=tx.read(|conn|catalog::load(conn,tx.path(),tx.project_id(),&association.descriptor.operation_id,limit))?.context("representation intent disappeared before commit")?;
                if current!=association {bail!("representation intent changed before commit");}
                io::verify_committed(&association,check)?;
                tx.write(|conn| {
                    let changed=conn.execute("UPDATE generation_representations SET state='COMMITTED' WHERE project_id=?1 AND operation_id=?2 AND descriptor_sha256=?3 AND state='WRITING'",params![tx.project_id(),association.descriptor.operation_id,association.digest])?;
                    if changed!=1 {bail!("representation commit ownership changed");}
                    Ok(())
                })?;
                tx.append_event("representations",None,"retained numerical representation published",serde_json::json!({"operation_id":association.descriptor.operation_id,"generation_id":self.proof.head.generation_id,"source_sha256":self.proof.source.checksum,"derived_sha256":association.descriptor.conversion.derived.checksum,"contract":association.descriptor.conversion.contract}))?;
                Ok(())
            })?;
        }
        io::verify_committed(&association, check)?;
        self.verify(check)?;
        Ok(association.descriptor)
    }
}

impl RepresentationSession {
    pub(super) fn local_for_share(
        &self,
        operation: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Association> {
        self.guard.validate(&self.db)?;
        let row = self
            .db
            .read(|conn| {
                catalog::load(
                    conn,
                    self.db.path(),
                    self.db.project_id(),
                    operation,
                    usize::try_from(self.plan.metadata.limits.max_json_bytes)?,
                )
            })?
            .context("representation sharing requires an existing local conversion")?;
        if row.state != "COMMITTED" {
            bail!("finish local representation publication before sharing it");
        }
        let source = self.source(
            &row.descriptor.source.head.generation_id,
            Path::new(&row.descriptor.source.source.path),
            check,
        )?;
        if source.proof != row.descriptor.source {
            bail!("shared representation original source authority changed");
        }
        io::verify_committed(&row, check)?;
        Ok(row)
    }
}

/// Explicit original/physical pair. Its real maintenance allowance and exclusion
/// remain borrowed for the whole decoder use; serialized descriptors lack this.
pub struct RepresentationView<'a> {
    descriptor: PublishedRepresentation,
    session: &'a RepresentationSession,
}
impl RepresentationView<'_> {
    pub fn original(&self) -> &ManifestArtifact {
        self.descriptor.source.input()
    }
    pub fn physical(&self) -> &ManifestArtifact {
        &self.descriptor.conversion.derived
    }
    pub fn descriptor(&self) -> &PublishedRepresentation {
        &self.descriptor
    }
    pub fn verify(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        let fresh = self.session.source(
            &self.descriptor.source.head.generation_id,
            Path::new(&self.descriptor.source.source.path),
            check,
        )?;
        if fresh.proof != self.descriptor.source {
            bail!("representation original authority changed before use");
        }
        let db = &self.session.db;
        let row = db
            .read(|conn| {
                catalog::load(
                    conn,
                    db.path(),
                    db.project_id(),
                    &self.descriptor.operation_id,
                    usize::try_from(self.session.plan.metadata.limits.max_json_bytes)?,
                )
            })?
            .context("published representation disappeared")?;
        if row.state != "COMMITTED" || row.descriptor != self.descriptor {
            bail!("published representation association changed before use");
        }
        io::verify_committed(&row, check)
    }
}
impl RepresentationSource<'_> {
    pub fn published(
        &self,
        operation: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<RepresentationView<'_>>> {
        uuid::Uuid::parse_str(operation).context("invalid representation operation identity")?;
        self.verify(check)?;
        let db = &self.session.db;
        let Some(row) = db.read(|conn| {
            catalog::load(
                conn,
                db.path(),
                db.project_id(),
                operation,
                usize::try_from(self.session.plan.metadata.limits.max_json_bytes)?,
            )
        })?
        else {
            return Ok(None);
        };
        if row.descriptor.source != self.proof {
            bail!("representation belongs to another original source");
        }
        if row.state != "COMMITTED" {
            bail!("representation publication is unfinished");
        }
        io::verify_committed(&row, check)?;
        Ok(Some(RepresentationView {
            descriptor: row.descriptor,
            session: self.session,
        }))
    }
}
