//! Separate derived-representation authority; original scientific seals remain
//! unchanged. No maintenance-marked Database or exclusion capability escapes.
mod conversion;
mod source;
pub use conversion::{ConversionKind, ConversionReceipt, RepresentationEncoding};
pub(crate) mod catalog;
mod publication;
mod readers;
pub use readers::{
    RepresentationMigrationCandidate, RepresentationMigrationCatalog, RepresentationMigrationState,
    RepresentationReadOutcome, RepresentationReadPlan, RepresentationReadSession,
    RepresentationReadView, RepresentationReadWait,
};
pub(crate) mod sharing;
pub use sharing::{AdmittedRepresentationShare, RepresentationShareReport, SharedRepresentation};
pub(crate) mod retention;
use super::*;
use crate::resources::{ResourceRequest, ResourceReservation};
pub use catalog::PublishedRepresentation;
pub use publication::{RepresentationView, VerifiedRepresentation};
use std::sync::Arc;

/// Scalar catalog measurements can survive a capacity wait without decoded
/// scientific requests, producer manifests or result collections.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RepresentationMetadataPlan {
    observed: GenerationMetadataPlan,
    metadata: GenerationMetadataPlan,
}
impl RepresentationMetadataPlan {
    pub fn request(self) -> ResourceRequest {
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: self.metadata.memory_bytes,
            disks: vec![],
        }
    }
    pub fn with_work(self, mut work: ResourceRequest) -> Result<ResourceRequest> {
        work.cpu_threads = work.cpu_threads.max(1);
        work.memory_bytes = work
            .memory_bytes
            .checked_add(self.metadata.memory_bytes)
            .context("representation metadata and work memory overflow")?;
        Ok(work)
    }
}

pub struct RepresentationSession {
    db: Database,
    plan: RepresentationMetadataPlan,
    guard: Arc<pins::MaintenanceGuard>,
}
impl RepresentationSession {
    /// Validate the sum of live catalog decoding and codec work, rather than
    /// spending the same memory promise independently in both components.
    pub fn work_for(&self, request: ResourceRequest) -> Result<&ResourceReservation> {
        self.guard.validate(&self.db)?;
        let complete = self.plan.with_work(request)?;
        let work = self.guard.work();
        let actual = &work.snapshot().requested;
        if actual.cpu_threads < complete.cpu_threads || actual.memory_bytes < complete.memory_bytes
        {
            bail!("representation work requires metadata and codec capacity together");
        }
        // Disk destinations are additionally checked by the concrete codec,
        // which knows the lifetimes of private input/output copies.
        Ok(work)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepresentationTextLayout {
    Plain,
    GeneAnnotations,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepresentationRequestEvidence {
    CatalogAndProducer,
    Catalog,
    SealedProducer,
    OpaqueOriginalSeal,
}

/// Serializable description of original evidence. Decoding a document confers
/// no live authority; `RepresentationSource` requires fresh sealed-generation
/// and producer verification under a real admitted maintenance session.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RepresentationSourceProof {
    schema_version: u32,
    project_id: String,
    head: GenerationHead,
    inventory_sha256: String,
    registry_sha256: String,
    seal_file: ManifestArtifact,
    source: ManifestArtifact,
    layout: RepresentationTextLayout,
    request_evidence: RepresentationRequestEvidence,
    producer: ManifestArtifact,
    producer_tool_versions: std::collections::BTreeMap<String, String>,
}
impl RepresentationSourceProof {
    pub fn input(&self) -> &ManifestArtifact {
        &self.source
    }
    pub fn layout(&self) -> RepresentationTextLayout {
        self.layout
    }
    pub fn request_evidence(&self) -> RepresentationRequestEvidence {
        self.request_evidence
    }
    pub fn generation(&self) -> &GenerationHead {
        &self.head
    }
    pub fn producer(&self) -> &ManifestArtifact {
        &self.producer
    }
    pub fn producer_tool_versions(&self) -> &std::collections::BTreeMap<String, String> {
        &self.producer_tool_versions
    }
}
/// A proof cannot act as a live maintenance capability by itself. This borrow
/// keeps its real project exclusion and complete allowance alive during use.
pub struct RepresentationSource<'a> {
    proof: RepresentationSourceProof,
    session: &'a RepresentationSession,
}
impl RepresentationSource<'_> {
    pub fn proof(&self) -> &RepresentationSourceProof {
        &self.proof
    }
    pub fn verify(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        self.session.guard.validate(&self.session.db)?;
        let fresh = self.session.source(
            &self.proof.head.generation_id,
            Path::new(&self.proof.source.path),
            check,
        )?;
        if fresh.proof != self.proof {
            bail!("original representation source authority changed");
        }
        Ok(())
    }
}

impl Database {
    /// Promote an admitted read-only preview into genuine exclusive maintenance.
    /// Only known additive operational schemas are upgraded; source metadata is
    /// never reconstructed or backfilled here. No writable Database escapes.
    pub fn representation_migration_session(
        &self,
        plan: RepresentationMetadataPlan,
        work: Arc<ResourceReservation>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<RepresentationSession>> {
        check()?;
        if work.snapshot().requested.memory_bytes < plan.metadata.memory_bytes {
            bail!("format migration requires its complete metadata allowance");
        }
        crate::resources::validate_disk_destinations(
            &work.snapshot().requested.disks,
            &[crate::resources::DiskRequest {
                path: self
                    .path()
                    .parent()
                    .context("format migration root missing")?
                    .into(),
                bytes: 16 * 1024 * 1024,
            }],
        )?;
        let Some(guard) = pins::MaintenanceGuard::acquire_inspected(self, work)? else {
            return Ok(None);
        };
        if self.representation_metadata_plan()? != plan {
            bail!("format migration catalog changed during admission; retry");
        }
        let inspected = self.with_inspection_limits(plan.metadata.limits)?;
        let db = inspected.representation_writer(&guard)?;
        check()?;
        db.upgrade_representation_catalog(&guard)?;
        if db.representation_metadata_plan()? != plan {
            bail!("format migration metadata changed after operational upgrade; retry");
        }
        check()?;
        Ok(Some(RepresentationSession { db, plan, guard }))
    }

    fn representation_observed_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        let headers:i64=self.read(|conn|Ok(conn.query_row(
            "SELECT COALESCE((SELECT SUM(256+octet_length(generation_id)+octet_length(project_id)+octet_length(output_group)+octet_length(stage)+octet_length(subject)+octet_length(attempt_id)+octet_length(payload_path)+COALESCE(octet_length(request_sha256),0)+octet_length(state)) FROM artifact_generations WHERE project_id=?1),0) + COALESCE((SELECT SUM(128+octet_length(project_id)+octet_length(request_sha256)+octet_length(stage)+octet_length(policy_sha256)) FROM scientific_requests WHERE project_id=?1),0)",
            [self.project_id()],|row|row.get(0))?))?;
        let representations = self.read(|conn| {
            catalog::encoded_bytes(conn)?
                .checked_add(sharing::catalog::encoded_bytes(conn)?)
                .context("local and shared representation metadata overflow")
        })?;
        self.shared_result_metadata_plan()?
            .with_additional_metadata(representations)?
            .with_additional_metadata(headers.try_into()?)
    }
    pub fn representation_metadata_plan(&self) -> Result<RepresentationMetadataPlan> {
        // Includes every original inventory/registry, request, binding and
        // producer-manifest byte before JSON decoding. Future receipts have a
        // separate fixed envelope within the admitted publication phase.
        let observed = self.representation_observed_metadata_plan()?;
        let metadata = observed.with_additional_metadata(
            catalog::MAX_DESCRIPTOR as u64 + sharing::catalog::MAX_DESCRIPTOR as u64 + 32 * 1024,
        )?;
        Ok(RepresentationMetadataPlan { observed, metadata })
    }
    pub fn representation_session(
        &self,
        plan: RepresentationMetadataPlan,
        work: Arc<ResourceReservation>,
    ) -> Result<Option<RepresentationSession>> {
        if work.snapshot().requested.memory_bytes < plan.metadata.memory_bytes {
            bail!("representation maintenance requires its complete metadata allowance");
        }
        let Some(guard) = pins::MaintenanceGuard::acquire(self, work)? else {
            return Ok(None);
        };
        if self.representation_metadata_plan()? != plan {
            bail!("representation catalog changed during resource admission; retry");
        }
        let mut db = self.with_inspection_limits(plan.metadata.limits)?;
        db.generation_maintenance = true;
        guard.validate(&db)?;
        Ok(Some(RepresentationSession { db, plan, guard }))
    }
}
