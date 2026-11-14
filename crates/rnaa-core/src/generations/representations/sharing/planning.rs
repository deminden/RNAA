//! Drop decoded source, exclusive maintenance and full work before blob waits.
use super::*;
use crate::resources::{DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig};
use std::time::{Duration, Instant};

const CATALOG_DISK: u64 = 16 * 1024 * 1024;
const COPY_MEMORY: u64 = 2 * 1024 * 1024 + 64 * 1024;
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Locations {
    data: PathBuf,
    shared: PathBuf,
    project: PathBuf,
    devices: [u64; 3],
}
fn device(path: &Path) -> Result<u64> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let mut cursor = path;
        loop {
            match fs::metadata(cursor) {
                Ok(metadata) => return Ok(metadata.dev()),
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                    cursor = cursor
                        .parent()
                        .context("disk destination has no existing ancestor")?
                }
                Err(error) => return Err(error.into()),
            }
        }
    }
    #[cfg(not(unix))]
    {
        let _ = path;
        bail!("representation sharing requires a qualified Unix filesystem");
    }
}
impl Locations {
    pub(super) fn capture(db: &Database, store: &SharedStore, sha: &str) -> Result<Self> {
        let data = store.representation_data_directory(sha)?;
        let shared = store.root().to_path_buf();
        let project = fs::canonicalize(
            db.path()
                .parent()
                .context("representation sharing project root missing")?,
        )?;
        let devices = [device(&data)?, device(&shared)?, device(&project)?];
        Ok(Self {
            data,
            shared,
            project,
            devices,
        })
    }
    fn disks(&self, bytes: u64) -> Result<Vec<DiskRequest>> {
        Ok(vec![
            DiskRequest {
                path: self.data.clone(),
                bytes: bytes
                    .checked_add(64 * 1024)
                    .context("shared representation copy footprint overflow")?,
            },
            DiskRequest {
                path: self.shared.clone(),
                bytes: CATALOG_DISK,
            },
            DiskRequest {
                path: self.project.clone(),
                bytes: CATALOG_DISK,
            },
        ])
    }
}
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Plan {
    pub metadata: RepresentationMetadataPlan,
    pub fingerprint: String,
    pub sha: String,
    pub bytes: u64,
    pub locations: Locations,
}
impl Plan {
    pub(super) fn capture(
        session: &RepresentationSession,
        store: &SharedStore,
        operation: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let local = session.local_for_share(operation, check)?;
        let bytes = local.descriptor.conversion.derived.bytes;
        let sha = local.descriptor.conversion.derived.checksum.clone();
        let fingerprint = super::super::catalog::digest(crate::util::serialize_json_checked(
            &local,
            Some(session.plan.metadata.limits.max_json_bytes),
            check,
        )?);
        let locations = Locations::capture(&session.db, store, &sha)?;
        if let Some(shared) = session.db.read(|conn| {
            catalog::load(
                conn,
                session.db.path(),
                session.db.project_id(),
                operation,
                usize::try_from(session.plan.metadata.limits.max_json_bytes)?,
            )
        })? && shared.descriptor.shared_root != store.root()
        {
            bail!("representation sharing intent belongs to another store; relocate it explicitly");
        }
        Ok(Self {
            metadata: session.plan,
            fingerprint,
            sha,
            bytes,
            locations,
        })
    }
    pub(super) fn request(&self) -> Result<ResourceRequest> {
        self.metadata.with_work(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: COPY_MEMORY,
            disks: self.locations.disks(self.bytes)?,
        })
    }
    pub(super) fn validate_work(&self, session: &RepresentationSession) -> Result<()> {
        let needed = self.request()?;
        let actual = &session.guard.work().snapshot().requested;
        if actual.cpu_threads < needed.cpu_threads || actual.memory_bytes < needed.memory_bytes {
            bail!("shared representation requires complete metadata and copy capacity together");
        }
        crate::resources::validate_disk_destinations(&actual.disks, &needed.disks)
    }
}

#[derive(Debug, Serialize)]
pub struct RepresentationShareReport {
    pub schema_version: u32,
    pub operation_id: String,
    pub shared_root: PathBuf,
    pub busy: bool,
    pub representation: Option<SharedRepresentation>,
}
pub struct AdmittedRepresentationShare {
    report: RepresentationShareReport,
    _work: Option<ResourceReservation>,
}
impl AdmittedRepresentationShare {
    pub fn report(&self) -> &RepresentationShareReport {
        &self.report
    }
}

impl Database {
    /// Publish one already durable conversion under separate admitted work.
    /// Codec staging must have been dropped before entering this phase.
    pub fn share_representation(
        &self,
        operation: &str,
        shared_root: &Path,
        config: &ResourceConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AdmittedRepresentationShare> {
        if self.read_only || self.job.is_some() || self.has_atomic_session() {
            bail!("representation sharing requires an idle writable project outside a transaction");
        }
        self.share_representation_inner(operation, shared_root, config, 0, check)
    }

    /// Share a verified local conversion from explicit read-only project
    /// inspection. Writable authority is constructed only inside admitted,
    /// exclusive maintenance; a writable Database never escapes to the caller.
    pub fn share_inspected_representation(
        &self,
        operation: &str,
        shared_root: &Path,
        config: &ResourceConfig,
        retained_memory_bytes: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AdmittedRepresentationShare> {
        if !self.read_only
            || self.job.is_some()
            || self.inspection_owner.is_some()
            || self.has_atomic_session()
        {
            bail!("inspected sharing requires an explicit idle project inspection context");
        }
        self.share_representation_inner(
            operation,
            shared_root,
            config,
            retained_memory_bytes,
            check,
        )
    }

    fn share_representation_inner(
        &self,
        operation: &str,
        shared_root: &Path,
        config: &ResourceConfig,
        retained_memory_bytes: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AdmittedRepresentationShare> {
        let check_memory = |needed: u64| -> Result<()> {
            let total = needed
                .checked_add(retained_memory_bytes)
                .context("retained migration state and sharing memory overflow")?;
            if total > config.limits()?.memory_bytes {
                bail!("retained migration state and sharing exceed configured memory capacity");
            }
            Ok(())
        };
        check_memory(32 * 1024 * 1024)?;
        uuid::Uuid::parse_str(operation)?;
        if shared_root.as_os_str().is_empty() || shared_root.as_os_str().len() > 16 * 1024 {
            bail!("shared root exceeds its bounded nonempty path envelope");
        }
        let root = canonical_missing_path(shared_root)?;
        let busy_report = || AdmittedRepresentationShare {
            report: RepresentationShareReport {
                schema_version: 1,
                operation_id: operation.into(),
                shared_root: root.clone(),
                busy: true,
                representation: None,
            },
            _work: None,
        };
        let Some(preflight) = pins::maintenance_lock(self)? else {
            return Ok(busy_report());
        };
        let source = Database::open_result_source(self.path(), self.project_id(), None)?;
        let exists:bool=source.read(|conn|Ok(conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_representations WHERE project_id=?1 AND operation_id=?2 AND state='COMMITTED')",params![self.project_id(),operation],|r|r.get(0))?))?;
        if !exists {
            bail!("representation sharing requires a committed local operation");
        }
        drop(preflight);
        let project = fs::canonicalize(
            self.path()
                .parent()
                .context("representation project root missing")?,
        )?;
        let resources = ExecutionResources::open(
            config,
            ReservationOwner {
                project_root: project,
                attempt_id: uuid::Uuid::new_v4().to_string(),
                stage: "representation_share".into(),
                run_accession: None,
            },
        )?;
        // Namespace/catalog initialization has no compute claim and precedes
        // all project exclusion and decoded scientific metadata.
        let bootstrap = resources.reserve(
            "store",
            ResourceRequest {
                cpu_threads: 0,
                memory_bytes: 32 * 1024 * 1024,
                disks: vec![DiskRequest {
                    path: root.clone(),
                    bytes: 32 * 1024 * 1024,
                }],
            },
            check,
        )?;
        check()?;
        let store = SharedStore::open(&root)?;
        drop(bootstrap);
        let busy = || AdmittedRepresentationShare {
            report: RepresentationShareReport {
                schema_version: 1,
                operation_id: operation.into(),
                shared_root: store.root().into(),
                busy: true,
                representation: None,
            },
            _work: None,
        };
        let mut waiting = None;
        let session_for = |metadata, work| {
            if self.read_only {
                self.representation_migration_session(metadata, work, check)
            } else {
                self.representation_session(metadata, work)
            }
        };
        loop {
            check()?;
            let metadata = source.representation_metadata_plan()?;
            check_memory(
                metadata
                    .request()
                    .memory_bytes
                    .checked_add(COPY_MEMORY)
                    .context("sharing metadata and copy memory overflow")?,
            )?;
            let inspect_request = if self.read_only {
                metadata.with_work(ResourceRequest {
                    cpu_threads: 1,
                    disks: vec![DiskRequest {
                        path: self.path().parent().unwrap().into(),
                        bytes: CATALOG_DISK,
                    }],
                    ..ResourceRequest::default()
                })?
            } else {
                metadata.request()
            };
            let inspect = Arc::new(resources.reserve("inspect", inspect_request, check)?);
            let Some(session) = session_for(metadata, inspect.clone())? else {
                return Ok(busy());
            };
            let plan = Plan::capture(&session, &store, operation, check)?;
            drop(session);
            drop(inspect);
            let work = Arc::new(resources.reserve("publish", plan.request()?, check)?);
            let Some(session) = session_for(plan.metadata, work.clone())? else {
                return Ok(busy());
            };
            let fresh = Plan::capture(&session, &store, operation, check)?;
            if fresh != plan {
                bail!("representation or sharing destinations changed during admission; retry");
            }
            plan.validate_work(&session)?;
            let result = session.share_once(&store, operation, &plan, check)?;
            drop(session);
            if let Some(representation) = result {
                let report = RepresentationShareReport {
                    schema_version: 1,
                    operation_id: operation.into(),
                    shared_root: store.root().into(),
                    busy: false,
                    representation: Some(representation),
                };
                let encoded = crate::util::serialize_json_checked(
                    &report,
                    Some(catalog::MAX_DESCRIPTOR as u64),
                    check,
                )?;
                let memory_bytes = (encoded.len() as u64)
                    .checked_mul(32)
                    .and_then(|n| n.checked_add(4096))
                    .context("representation sharing report memory overflow")?;
                let mut work = Arc::try_unwrap(work).map_err(|_| {
                    anyhow::anyhow!(
                        "sharing retained a full publication allowance after completion"
                    )
                })?;
                if work
                    .try_resize(ResourceRequest {
                        cpu_threads: 0,
                        memory_bytes,
                        disks: vec![],
                    })?
                    .is_some()
                {
                    bail!("representation report capacity unavailable after publication; retry");
                }
                return Ok(AdmittedRepresentationShare {
                    report,
                    _work: Some(work),
                });
            }
            let sha = plan.sha.clone();
            drop(fresh);
            drop(plan);
            drop(work);
            // Only the fixed-size content identity survives. There is no live
            // maintenance, codec, descriptor collection, CPU or payload promise.
            let wait = resources.reserve(
                "blob-wait",
                ResourceRequest {
                    cpu_threads: 0,
                    memory_bytes: 64 * 1024,
                    disks: vec![DiskRequest {
                        path: store.root().into(),
                        bytes: 64 * 1024,
                    }],
                },
                check,
            )?;
            let started = waiting.get_or_insert_with(Instant::now);
            loop {
                check()?;
                if store.representation_blob_available(&sha)? {
                    break;
                }
                if started.elapsed() >= Duration::from_secs(config.wait_seconds) {
                    bail!("shared representation blob remains busy; retry");
                }
                std::thread::sleep(Duration::from_millis(25));
            }
            drop(wait);
        }
    }
}
