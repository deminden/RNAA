//! Operational ownership is bound to the original, unchanged sealed authority.
use super::*;
use crate::db::{Connection, catalog_text, optional_catalog_text};
use crate::generations::registry::COMMITTED_GENERATION_DOCUMENTS;

pub(crate) const MAX_DESCRIPTOR: u64 = 32 * 1024;
pub(crate) const MAX_OWNER_DOCUMENT: usize = 64 * 1024 * 1024;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Descriptor {
    pub schema_version: u32,
    pub operation_id: String,
    pub created_at: String,
    pub project_id: String,
    pub generation_id: String,
    pub inventory_sha256: String,
    pub registry_sha256: String,
    pub file: ManifestArtifact,
    pub seal_file: ManifestArtifact,
    pub role: String,
    pub shared_root: PathBuf,
}
impl Descriptor {
    pub fn blob_id(&self) -> String {
        format!("sha256:{}", self.file.checksum)
    }
    pub fn storage_path(&self) -> PathBuf {
        storage_path(&self.shared_root, &self.file.checksum)
    }
    pub fn validate(
        &self,
        conn: &Connection,
        database: &Path,
        project: &str,
        maximum: usize,
    ) -> Result<()> {
        self.validate_identity(project)?;
        documents(
            conn,
            project,
            &self.generation_id,
            maximum,
            |_, inventory, registry| {
                if digest(inventory) != self.inventory_sha256
                    || digest(registry) != self.registry_sha256
                {
                    bail!("retained-view receipt differs from its original generation authority");
                }
                self.validate_documents(database, serde_json::from_str(inventory)?, registry)
            },
        )
    }

    pub(super) fn validate_identity(&self, project: &str) -> Result<()> {
        if self.schema_version != 1
            || self.project_id != project
            || chrono::DateTime::parse_from_rfc3339(&self.created_at).is_err()
            || uuid::Uuid::parse_str(&self.operation_id).is_err()
            || uuid::Uuid::parse_str(&self.generation_id).is_err()
            || self.file.kind != "GENERATION_FILE"
            || self.file.checksum_type != "sha256"
            || !super::super::valid_sha256(&self.file.checksum)
            || self.seal_file.kind != "RETAINED_SEAL"
            || self.seal_file.checksum_type != "sha256"
            || !super::super::valid_sha256(&self.seal_file.checksum)
            || !self.shared_root.is_absolute()
            || self
                .shared_root
                .components()
                .any(|p| matches!(p, std::path::Component::ParentDir))
        {
            bail!("invalid retained-view descriptor identity");
        }
        Ok(())
    }

    fn validate_documents(&self, database: &Path, seal: Seal, registry: &str) -> Result<()> {
        let records: Vec<ArtifactRecord> = serde_json::from_str(registry)?;
        let record = rnaa_runtime::at_most_one(
            records
                .iter()
                .filter(|record| record.path == self.file.path),
            || anyhow::anyhow!("duplicate retained generation registration"),
        )?;
        let payload =
            fs::canonicalize(database.parent().context("retained project root missing")?)?
                .join(".rnaa_generations")
                .join(&self.generation_id)
                .join("payload");
        if seal.schema_version != 1
            || seal.head.generation_id != self.generation_id
            || seal.head.payload_path != payload
            || !Path::new(&self.file.path).starts_with(&payload)
            || Path::new(&self.seal_file.path) != payload.parent().unwrap().join("seal.json")
            || !seal.files.contains(&self.file)
            || eligible(&seal, record, &self.file)? != Some(self.role.as_str())
        {
            bail!("retained-view receipt is not an eligible original sealed file");
        }
        Ok(())
    }
}

pub(super) fn storage_path(root: &Path, hash: &str) -> PathBuf {
    root.join(crate::shared_store::blob_relative(hash))
}

pub(crate) use rnaa_runtime::file_identity::InodeIdentity as ViewIdentity;

pub(super) fn view_identity(path: &Path) -> Result<ViewIdentity> {
    let metadata = path.symlink_metadata()?;
    if !metadata.is_file() || !metadata.permissions().readonly() {
        bail!("retained view must be a read-only regular file");
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if metadata.nlink() != 1 {
            bail!("retained views must have independent inodes");
        }
        Ok(ViewIdentity::of(&metadata))
    }
    #[cfg(not(unix))]
    {
        bail!("retained-view migration requires a qualified Unix filesystem");
    }
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub(crate) struct Association {
    pub descriptor: Descriptor,
    pub digest: String,
    pub state: String,
    pub method: Option<ViewMethod>,
    pub identity: Option<ViewIdentity>,
}

impl Association {
    pub(crate) fn owns_blob(&self, root: &Path, sha256: &str, bytes: u64) -> bool {
        self.state == "COMMITTED"
            && self.descriptor.file.checksum == sha256
            && self.descriptor.file.bytes == bytes
            && self.descriptor.shared_root == root
    }
}

pub(super) fn documents<T>(
    conn: &Connection,
    project: &str,
    id: &str,
    limit: usize,
    read: impl FnOnce(&rusqlite::Row<'_>, &str, &str) -> Result<T>,
) -> Result<T> {
    conn.query_optional_cached(
        COMMITTED_GENERATION_DOCUMENTS,
        params![project, id],
        |row| {
            read(
                row,
                catalog_text(row, 3, limit as u64)?,
                catalog_text(row, 4, limit as u64)?,
            )
        },
    )?
    .context("committed retained generation disappeared")
}

pub(crate) fn load_bounded(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: Option<&str>,
    path: &str,
    maximum: usize,
) -> Result<Option<Association>> {
    load_matching(conn, project, path, generation, maximum, |descriptor| {
        descriptor.validate(conn, database, project, maximum)
    })
}

pub(super) fn load_matching(
    conn: &Connection,
    project: &str,
    path: &str,
    generation: Option<&str>,
    maximum: usize,
    validate: impl FnOnce(&Descriptor) -> Result<()>,
) -> Result<Option<Association>> {
    let generation_filter = generation.map_or("", |_| "AND generation_id=?3");
    let mut stmt = conn.prepare_cached(&format!(
        "SELECT generation_id, descriptor_json, descriptor_sha256, state, method, view_identity_json
         FROM generation_shared_views
         WHERE project_id=?1 AND artifact_path=?2 {generation_filter} LIMIT 2"
    ))?;
    let mut rows = stmt.query(rusqlite::params_from_iter(
        [project, path].into_iter().chain(generation),
    ))?;
    let Some(row) = rows.next()? else {
        return Ok(None);
    };
    let association = parse_association(row, 0, path, maximum)?;
    if rows.next()?.is_some() {
        return Err(crate::error::Condition::InputChanged
            .with_message("retained-view path has multiple generation owners"));
    }
    validate(&association.descriptor)?;
    Ok(Some(association))
}

fn parse_association(
    row: &rusqlite::Row<'_>,
    column: usize,
    path: &str,
    maximum: usize,
) -> Result<Association> {
    let generation = catalog_text(row, column, 36)?;
    let json = catalog_text(row, column + 1, MAX_DESCRIPTOR.min(maximum as u64))?;
    let hash = catalog_text(row, column + 2, 64)?;
    let state = catalog_text(row, column + 3, 16)?;
    if digest(json) != hash {
        bail!("retained-view descriptor checksum changed");
    }
    let descriptor: Descriptor = serde_json::from_str(json)?;
    if descriptor.generation_id != generation || descriptor.file.path != path {
        bail!("retained-view catalog key differs from its descriptor");
    }
    let method = optional_catalog_text(row, column + 4, 16)?
        .map(|m| serde_json::from_value(serde_json::Value::String(m.to_owned())))
        .transpose()?;
    let identity = optional_catalog_text(row, column + 5, 256)?
        .map(serde_json::from_str::<ViewIdentity>)
        .transpose()?;
    if !matches!(
        (state, method, identity.as_ref()),
        ("PREPARED", None, None) | ("COMMITTED", Some(_), Some(_))
    ) {
        bail!("retained-view handoff state is inconsistent");
    }
    Ok(Association {
        descriptor,
        digest: hash.to_owned(),
        state: state.to_owned(),
        method,
        identity,
    })
}

pub(super) fn eligible(
    seal: &Seal,
    record: Option<&ArtifactRecord>,
    file: &ManifestArtifact,
) -> Result<Option<&'static str>> {
    if let Some(record) = record {
        if !record.matches_witness(file) {
            bail!("retained registration differs from its sealed file");
        }
        return Ok(seal
            .head
            .output_group
            .shared_payload_kinds()
            .contains(&record.kind)
            .then(|| record.kind.as_str()));
    }
    // The original complete seal, not a filename convention, grants ownership.
    // Preserve unregistered correlation data as auxiliary; do not promote its
    // scientific type or extend the frozen public artifact registry.
    Ok((seal.head.output_group == OutputGroup::Corr
        && Path::new(&file.path).starts_with(seal.head.payload_path.join("corr"))
        && Path::new(&file.path)
            .extension()
            .is_some_and(|e| matches!(e.to_str(), Some("h5" | "tsv" | "csv"))))
    .then_some("SEALED_AUXILIARY"))
}

pub(crate) fn overlay_record(
    conn: &Connection,
    database: &Path,
    row: &rusqlite::Row<'_>,
    column: usize,
    record: &mut ArtifactRecord,
    maximum: usize,
) -> Result<()> {
    if matches!(row.get_ref(column)?, rusqlite::types::ValueRef::Null) {
        return Ok(());
    }
    if row.get::<_, bool>(column + 6)? {
        return Err(crate::error::Condition::InputChanged
            .with_message("retained-view path has multiple generation owners"));
    }
    let association = parse_association(row, column, &record.path, maximum)?;
    association
        .descriptor
        .validate(conn, database, &record.project_id, maximum)?;
    if association.state != "COMMITTED" {
        return Ok(());
    }
    let descriptor = association.descriptor;
    if record.checksum_type != descriptor.file.checksum_type
        || record.checksum != descriptor.file.checksum
        || record.bytes != descriptor.file.bytes
        || record.kind.as_str() != descriptor.role
    {
        bail!("active artifact differs from its retained-view association");
    }
    record.blob_id = Some(descriptor.blob_id());
    record.shared_path = Some(descriptor.storage_path().display().to_string());
    Ok(())
}
