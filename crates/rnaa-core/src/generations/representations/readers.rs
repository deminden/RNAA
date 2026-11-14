//! Shared read exclusion is distinct from writable maintenance authority. Logical
//! original witnesses never become byte witnesses for a different representation.
use super::*;
use crate::{
    generations::GenerationStorePin, shared_store::representation_readers::RepresentationBlob,
};
mod migration;
mod planning;
pub use migration::{
    RepresentationMigrationCandidate, RepresentationMigrationCatalog, RepresentationMigrationState,
};
pub use planning::{RepresentationReadPlan, RepresentationReadWait};

pub struct RepresentationReadSession {
    db: Database,
    plan: RepresentationMetadataPlan,
    work: Arc<ResourceReservation>,
    _pin: Arc<GenerationStorePin>,
}
pub enum RepresentationReadOutcome<'a> {
    Unavailable,
    Busy(RepresentationReadWait),
    Ready(Box<RepresentationReadView<'a>>),
}
/// Borrowed read authority cannot publish a representation or manufacture the
/// writable maintenance source required by a verified codec.
///
/// ```compile_fail
/// use rnaa_core::generations::representations::{RepresentationReadView, VerifiedRepresentation};
/// fn publish_from_reader(view: &RepresentationReadView<'_>, codec: &impl VerifiedRepresentation) {
///     let _ = view.publish_verified(codec, &|| Ok(()));
/// }
/// ```
pub struct RepresentationReadView<'a> {
    session: &'a RepresentationReadSession,
    local: catalog::Association,
    shared: Option<sharing::Association>,
    blob: Option<RepresentationBlob>,
    plan: RepresentationReadPlan,
}
impl Database {
    /// Scalar discovery does not decode optional operational descriptors. Legacy
    /// catalogs without this feature preserve their ordinary reader behavior.
    pub fn representation_read_metadata_plan(&self) -> Result<Option<RepresentationMetadataPlan>> {
        let present=self.read(|conn| {
            let table=catalog::table_exists(conn)?;
            let required:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM schema_migrations WHERE version='0024_representations')",[],|r|r.get(0))?;
            if table!=required {bail!("representation catalog and migration authority differ");}
            let local=if table {conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_representations)",[],|r|r.get::<_,bool>(0))?} else {false};
            let shared=sharing::catalog::table_available(conn)? && conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_shared_representations)",[],|r|r.get::<_,bool>(0))?;
            if shared && !local {bail!("shared representations lost their mandatory local catalog");}
            Ok(local)
        })?;
        present
            .then(|| self.representation_metadata_plan())
            .transpose()
    }
    /// A busy project returns immediately. Drop full work before waiting/retrying.
    pub fn representation_read_session(
        &self,
        plan: RepresentationMetadataPlan,
        work: Arc<ResourceReservation>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<RepresentationReadSession>> {
        if self.has_atomic_session() {
            bail!("representation readers cannot retain a project write transaction");
        }
        check()?;
        let path = fs::canonicalize(self.path())?;
        let request = &work.snapshot().requested;
        if work.snapshot().owner.project_root
            != path
                .parent()
                .context("representation reader root missing")?
            || request.cpu_threads < 1
            || request.memory_bytes < plan.metadata.memory_bytes
        {
            bail!("representation reader requires its own admitted metadata allowance");
        }
        crate::resources::validate_disk_destinations(
            &request.disks,
            &[crate::resources::DiskRequest {
                path: path.parent().unwrap().into(),
                bytes: 64 * 1024,
            }],
        )?;
        let Some(pin) = GenerationStorePin::try_acquire_read_only(&path)? else {
            return Ok(None);
        };
        let db = Database::open_result_source(&path, self.project_id(), None)?
            .with_inspection_limits(plan.metadata.limits)?;
        if db.representation_metadata_plan()? != plan {
            bail!("representation catalog changed during reader admission; retry");
        }
        check()?;
        Ok(Some(RepresentationReadSession {
            db,
            plan,
            work,
            _pin: pin,
        }))
    }
}
impl RepresentationReadSession {
    /// Authenticate one original under the live read pin. The returned DTO
    /// grants neither writable maintenance nor publication authority.
    pub fn source_proof(
        &self,
        generation: &str,
        path: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationSourceProof> {
        source::authenticate(&self.db, self.plan, generation, path, check)
    }

    pub fn work_for(&self, decode: ResourceRequest) -> Result<&ResourceReservation> {
        let needed = self.plan.with_work(decode)?;
        let actual = &self.work.snapshot().requested;
        if actual.cpu_threads < needed.cpu_threads || actual.memory_bytes < needed.memory_bytes {
            bail!("representation decoder requires metadata and complete decoder memory together");
        }
        crate::resources::validate_disk_destinations(&actual.disks, &needed.disks)?;
        Ok(&self.work)
    }
    fn association(
        &self,
        generation: &str,
        original: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<(catalog::Association, Option<sharing::Association>)>> {
        check()?;
        let db = &self.db;
        let available=db.read(|conn| {
            let present=catalog::table_exists(conn)?;
            let required:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM schema_migrations WHERE version='0024_representations')",[],|r|r.get(0))?;
            if present!=required {bail!("representation catalog and migration authority differ");}
            Ok(present)
        })?;
        if !available {
            return Ok(None);
        }
        let rows = db.read(|conn| {
            catalog::generation_rows(
                conn,
                db.path(),
                db.project_id(),
                generation,
                usize::try_from(self.plan.metadata.limits.max_json_bytes)?,
            )
        })?;
        let mut selected = None;
        for row in rows {
            if row.state != "COMMITTED" || row.descriptor.source.source.path != original.path {
                continue;
            }
            let date = chrono::DateTime::parse_from_rfc3339(&row.descriptor.created_at)?;
            let key = (date, row.descriptor.operation_id.clone());
            if selected.as_ref().is_none_or(|(old, _)| &key > old) {
                selected = Some((key, row));
            }
        }
        let Some((_, local)) = selected else {
            return Ok(None);
        };
        let proof =
            source::authenticate(db, self.plan, generation, Path::new(&original.path), check)?;
        if proof != local.descriptor.source || &proof.source != original {
            bail!("selected representation differs from its original scientific artifact");
        }
        publication::verify_local_association(&local, check)?;
        let shared = db.read(|conn| {
            sharing::catalog::load(
                conn,
                db.path(),
                db.project_id(),
                local.descriptor.operation_id(),
                usize::try_from(self.plan.metadata.limits.max_json_bytes)?,
            )
        })?;
        Ok(Some((local, shared)))
    }
    pub fn plan_selection(
        &self,
        generation: &str,
        original: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<RepresentationReadPlan>> {
        self.association(generation, original, check)?
            .map(|(local, shared)| RepresentationReadPlan::capture(&local, shared.as_ref()))
            .transpose()
    }
    pub fn select_plan(
        &self,
        plan: &RepresentationReadPlan,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationReadOutcome<'_>> {
        let Some((local, shared)) =
            self.association(plan.generation_id(), plan.original(), check)?
        else {
            bail!("planned representation disappeared during reader admission");
        };
        if RepresentationReadPlan::capture(&local, shared.as_ref())? != *plan {
            bail!("selected representation changed during reader admission; retry");
        }
        // A read-only SQLite WAL connection can still need shared-memory sidecar
        // pages. Admit this destination before opening the global catalog.
        self.work_for(plan.pin_request())?;
        plan.validate_locations()?;
        let db = &self.db;
        let blob = if let Some(share) = &shared
            && share.state == "COMMITTED"
        {
            let Some(blob) = crate::shared_store::representation_readers::try_pin(
                db,
                &share.descriptor,
                &share.digest,
                check,
            )?
            else {
                return Ok(RepresentationReadOutcome::Busy(
                    RepresentationReadWait::new(plan)?,
                ));
            };
            Some(blob)
        } else {
            None
        };
        let view = RepresentationReadView {
            session: self,
            local,
            shared,
            blob,
            plan: plan.clone(),
        };
        view.verify(check)?;
        Ok(RepresentationReadOutcome::Ready(Box::new(view)))
    }
    pub fn select(
        &self,
        generation: &str,
        original: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationReadOutcome<'_>> {
        let Some(plan) = self.plan_selection(generation, original, check)? else {
            return Ok(RepresentationReadOutcome::Unavailable);
        };
        self.select_plan(&plan, check)
    }
}
impl RepresentationReadView<'_> {
    pub fn plan(&self) -> &RepresentationReadPlan {
        &self.plan
    }
    pub fn original(&self) -> &ManifestArtifact {
        &self.local.descriptor.source.source
    }
    pub fn physical(&self) -> &ManifestArtifact {
        self.blob
            .as_ref()
            .map_or(&self.local.descriptor.conversion.derived, |b| b.physical())
    }
    pub fn conversion(&self) -> &ConversionReceipt {
        &self.local.descriptor.conversion
    }
    pub fn descriptor(&self) -> &PublishedRepresentation {
        &self.local.descriptor
    }
    pub fn work_for(&self, decode: ResourceRequest) -> Result<&ResourceReservation> {
        self.session.work_for(decode)
    }
    pub fn verify(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        let session = self.session;
        let db = &session.db;
        let fresh = source::authenticate(
            db,
            session.plan,
            &self.local.descriptor.source.head.generation_id,
            Path::new(&self.original().path),
            check,
        )?;
        if fresh != self.local.descriptor.source {
            bail!("representation original authority changed before decoding");
        }
        let limit = usize::try_from(session.plan.metadata.limits.max_json_bytes)?;
        let current = db
            .read(|conn| {
                catalog::load(
                    conn,
                    db.path(),
                    db.project_id(),
                    self.descriptor().operation_id(),
                    limit,
                )
            })?
            .context("selected representation disappeared")?;
        let shared = db.read(|conn| {
            sharing::catalog::load(
                conn,
                db.path(),
                db.project_id(),
                self.descriptor().operation_id(),
                limit,
            )
        })?;
        if current != self.local || shared != self.shared {
            bail!("representation association changed before decoding");
        }
        self.plan.validate_locations()?;
        publication::verify_local_association(&current, check)?;
        if let Some(blob) = &self.blob {
            blob.verify(check)?;
        }
        check()
    }
}
