//! Global copies retain separate authority over an existing local conversion.
//! A deserialized descriptor grants no live maintenance or publication capability.
pub(super) mod catalog;
mod execution;
mod planning;
mod proof;
use super::*;
use crate::shared_store::SharedStore;
pub use planning::{AdmittedRepresentationShare, RepresentationShareReport};
pub(crate) use proof::{OwnershipClaim, OwnershipProof, prove_ownership};

pub(crate) fn pending_generations(db: &Database) -> Result<Vec<String>> {
    db.read(|conn| {
        if !catalog::table_available(conn)? {return Ok(Vec::new());}
        let mut budget=db.inspection_budget();
        let mut query=conn.prepare("SELECT DISTINCT generation_id FROM generation_shared_representations WHERE project_id=?1 AND state<>'COMMITTED'")?;
        Ok(query.query_map([db.project_id()],|row|{budget.charge(row)?;db.inspection_text(row,0)})?.collect::<std::result::Result<Vec<_>,_>>()?)
    })
}
pub(crate) fn reserved_namespace(database: &Path, source: &Path) -> Result<bool> {
    let root = fs::canonicalize(
        database
            .parent()
            .context("shared representation project root missing")?,
    )?;
    let managed = root.join(".rnaa_generations");
    let Ok(relative) = source.strip_prefix(managed) else {
        return Ok(false);
    };
    Ok(relative
        .components()
        .nth(1)
        .is_some_and(|c| c.as_os_str() == "representations"))
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SharedRepresentation {
    schema_version: u32,
    operation_id: String,
    generation_id: String,
    local_descriptor_sha256: String,
    created_at: String,
    shared_root: PathBuf,
    derived: ManifestArtifact,
}
impl SharedRepresentation {
    pub fn operation_id(&self) -> &str {
        &self.operation_id
    }
    pub fn generation_id(&self) -> &str {
        &self.generation_id
    }
    pub fn shared_root(&self) -> &Path {
        &self.shared_root
    }
    pub fn physical(&self) -> &ManifestArtifact {
        &self.derived
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Association {
    pub descriptor: SharedRepresentation,
    pub digest: String,
    pub state: String,
}

/// Only the admitted sharing executor constructs this brand. It retains the
/// original project exclusion and binds the exact local and sharing descriptors.
#[derive(Clone)]
pub(crate) struct Authority {
    guard: Arc<pins::MaintenanceGuard>,
    local: super::catalog::Association,
    shared: Association,
    locations: planning::Locations,
}
impl Authority {
    pub(crate) fn validate(&self, db: &Database, store: &SharedStore) -> Result<()> {
        self.validate_stage(db, store, false)
    }
    pub(crate) fn validate_committed(&self, db: &Database, store: &SharedStore) -> Result<()> {
        self.validate_stage(db, store, true)
    }
    fn validate_stage(&self, db: &Database, store: &SharedStore, committed: bool) -> Result<()> {
        self.guard.validate(db)?;
        self.validate_locations(db, store)?;
        let limit = usize::try_from(
            db.inspection_limits
                .context("representation sharing requires bounded metadata")?
                .max_json_bytes,
        )?;
        let local = db
            .read(|conn| {
                super::catalog::load(
                    conn,
                    db.path(),
                    db.project_id(),
                    &self.local.descriptor.operation_id,
                    limit,
                )
            })?
            .context("representation ownership lost its mandatory local descriptor")?;
        let shared = db
            .read(|conn| {
                catalog::load(
                    conn,
                    db.path(),
                    db.project_id(),
                    &self.shared.descriptor.operation_id,
                    limit,
                )
            })?
            .context("representation ownership lost its mandatory sharing descriptor")?;
        let mut expected = self.shared.clone();
        if committed {
            expected.state = "COMMITTED".into();
        }
        if local != self.local
            || shared != expected
            || self.shared.descriptor.shared_root != store.root()
        {
            bail!("representation sharing authority changed before global publication");
        }
        Ok(())
    }
    pub(crate) fn generation(&self) -> &str {
        &self.shared.descriptor.generation_id
    }
    pub(crate) fn source(&self) -> &ManifestArtifact {
        &self.shared.descriptor.derived
    }
    pub(crate) fn digest(&self) -> &str {
        &self.shared.digest
    }
    pub(crate) fn validate_locations(&self, db: &Database, store: &SharedStore) -> Result<()> {
        if self.locations
            != planning::Locations::capture(db, store, &self.shared.descriptor.derived.checksum)?
        {
            bail!("representation destinations changed filesystem during admission or copying");
        }
        Ok(())
    }
}
