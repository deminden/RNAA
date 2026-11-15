//! Operational ownership is bound to the original, unchanged sealed authority.
use super::*;
use rusqlite::Connection;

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
        let hash = &self.file.checksum;
        self.shared_root
            .join("blobs/sha256")
            .join(&hash[..2])
            .join(&hash[2..4])
            .join(hash)
    }
    pub fn validate(
        &self,
        conn: &Connection,
        database: &Path,
        project: &str,
        maximum: usize,
    ) -> Result<()> {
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
        let (inventory, registry) = documents(conn, project, &self.generation_id, maximum)?;
        if digest(&inventory) != self.inventory_sha256 || digest(&registry) != self.registry_sha256
        {
            bail!("retained-view receipt differs from its original generation authority");
        }
        let seal: Seal = serde_json::from_str(&inventory)?;
        let records: Vec<ArtifactRecord> = serde_json::from_str(&registry)?;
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
            || eligible(&seal, &records, &self.file)? != Some(self.role.clone())
        {
            bail!("retained-view receipt is not an eligible original sealed file");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub(crate) struct ViewIdentity {
    pub device: u64,
    pub inode: u64,
}
impl ViewIdentity {
    pub fn capture(path: &Path) -> Result<Self> {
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
            Ok(Self {
                device: metadata.dev(),
                inode: metadata.ino(),
            })
        }
        #[cfg(not(unix))]
        {
            bail!("retained-view migration requires a qualified Unix filesystem");
        }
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

pub(crate) fn table_exists(conn: &Connection) -> Result<bool> {
    Ok(conn.query_row("SELECT EXISTS(SELECT 1 FROM sqlite_master WHERE type='table' AND name='generation_shared_views')",
        [], |row| row.get(0))?)
}

fn text_cell(row: &rusqlite::Row<'_>, index: usize, limit: usize) -> rusqlite::Result<String> {
    let value = row
        .get_ref(index)?
        .as_str()
        .map_err(|_| rusqlite::Error::InvalidQuery)?;
    if value.len() > limit {
        return Err(rusqlite::Error::FromSqlConversionFailure(
            index,
            rusqlite::types::Type::Text,
            std::io::Error::other("retained-view catalog text exceeds its admitted byte limit")
                .into(),
        ));
    }
    Ok(value.into())
}
fn optional_cell(
    row: &rusqlite::Row<'_>,
    index: usize,
    limit: usize,
) -> rusqlite::Result<Option<String>> {
    if matches!(row.get_ref(index)?, rusqlite::types::ValueRef::Null) {
        Ok(None)
    } else {
        Ok(Some(text_cell(row, index, limit)?))
    }
}
pub(crate) fn documents(
    conn: &Connection,
    project: &str,
    id: &str,
    limit: usize,
) -> Result<(String, String)> {
    Ok(conn.query_row("SELECT inventory_json,artifacts_json FROM artifact_generations WHERE project_id=?1 AND generation_id=?2 AND state='COMMITTED'",
        params![project,id], |row| Ok((text_cell(row,0,limit)?,text_cell(row,1,limit)?)))?)
}

pub(crate) fn load(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    path: &str,
) -> Result<Option<Association>> {
    load_bounded(
        conn,
        database,
        project,
        generation,
        path,
        MAX_OWNER_DOCUMENT,
    )
}

pub(crate) fn load_bounded(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    path: &str,
    maximum: usize,
) -> Result<Option<Association>> {
    if !table_exists(conn)? {
        return Ok(None);
    }
    let row = conn.query_row("SELECT descriptor_json,descriptor_sha256,state,method,view_identity_json FROM generation_shared_views WHERE project_id=?1 AND generation_id=?2 AND artifact_path=?3",
        params![project,generation,path], |row| Ok((text_cell(row,0,(MAX_DESCRIPTOR as usize).min(maximum))?,
            text_cell(row,1,64)?,text_cell(row,2,16)?,optional_cell(row,3,16)?,optional_cell(row,4,256)?))).optional()?;
    let Some((json, hash, state, method, identity)) = row else {
        return Ok(None);
    };
    if digest(&json) != hash {
        bail!("retained-view descriptor checksum changed");
    }
    let descriptor: Descriptor = serde_json::from_str(&json)?;
    if descriptor.generation_id != generation || descriptor.file.path != path {
        bail!("retained-view catalog key differs from its descriptor");
    }
    descriptor.validate(conn, database, project, maximum)?;
    let method = method
        .map(|m| serde_json::from_value(serde_json::Value::String(m)))
        .transpose()?;
    let identity = identity
        .map(|s| -> Result<ViewIdentity> {
            if s.len() > 256 {
                bail!("retained-view identity exceeds its envelope");
            }
            Ok(serde_json::from_str(&s)?)
        })
        .transpose()?;
    if !matches!(
        (state.as_str(), method, identity.as_ref()),
        ("PREPARED", None, None) | ("COMMITTED", Some(_), Some(_))
    ) {
        bail!("retained-view handoff state is inconsistent");
    }
    Ok(Some(Association {
        descriptor,
        digest: hash,
        state,
        method,
        identity,
    }))
}

pub(crate) fn load_path_bounded(
    conn: &Connection,
    database: &Path,
    project: &str,
    path: &str,
    maximum: usize,
) -> Result<Option<Association>> {
    if !table_exists(conn)? {
        return Ok(None);
    }
    let ids = conn.prepare("SELECT generation_id FROM generation_shared_views WHERE project_id=?1 AND artifact_path=?2 LIMIT 2")?
        .query_map(params![project,path],|row| text_cell(row,0,36))?
        .collect::<std::result::Result<Vec<_>,_>>()?;
    match ids.as_slice() {
        [] => Ok(None),
        [id] => load_bounded(conn, database, project, id, path, maximum),
        _ => bail!("retained-view path has multiple generation owners"),
    }
}

pub(crate) fn all(conn: &Connection, database: &Path, project: &str) -> Result<Vec<Association>> {
    if !table_exists(conn)? {
        return Ok(Vec::new());
    }
    let keys=conn.prepare("SELECT generation_id,artifact_path FROM generation_shared_views WHERE project_id=?1 ORDER BY generation_id,artifact_path")?
        .query_map([project],|row|Ok((text_cell(row,0,36)?,text_cell(row,1,16*1024)?)))?
        .collect::<std::result::Result<Vec<_>,_>>()?;
    keys.into_iter()
        .map(|(id, path)| {
            load(conn, database, project, &id, &path)?
                .context("retained-view association disappeared")
        })
        .collect()
}

pub(crate) fn operational_record(
    association: &Association,
    records: &[ArtifactRecord],
) -> Result<ArtifactRecord> {
    let descriptor = &association.descriptor;
    let mut record = if let Some(original) = records.iter().find(|r| r.path == descriptor.file.path)
    {
        original.clone()
    } else {
        if descriptor.role != "SEALED_AUXILIARY" {
            bail!("retained view lost its original role");
        }
        ArtifactRecord {
            project_id: descriptor.project_id.clone(),
            run_accession: None,
            kind: ArtifactKind::SealedAuxiliary,
            path: descriptor.file.path.clone(),
            blob_id: None,
            shared_path: None,
            checksum_type: "sha256".into(),
            checksum: descriptor.file.checksum.clone(),
            bytes: descriptor.file.bytes,
            created_at: descriptor.created_at.clone(),
        }
    };
    record.blob_id = Some(descriptor.blob_id());
    record.shared_path = Some(descriptor.storage_path().display().to_string());
    Ok(record)
}

pub(super) fn eligible(
    seal: &Seal,
    records: &[ArtifactRecord],
    file: &ManifestArtifact,
) -> Result<Option<String>> {
    use crate::ArtifactKind::*;
    let matching = records
        .iter()
        .filter(|r| r.path == file.path)
        .collect::<Vec<_>>();
    if matching.len() > 1 {
        bail!("duplicate retained generation registration");
    }
    if let Some(record) = matching.first() {
        if record.checksum_type != file.checksum_type
            || record.checksum != file.checksum
            || record.bytes != file.bytes
        {
            bail!("retained registration differs from its sealed file");
        }
        let accepted = matches!(
            (seal.head.output_group, record.kind),
            (
                OutputGroup::Refs,
                ReferenceCdna
                    | ReferenceGtf
                    | ReferenceIndex
                    | ReferenceTx2Gene
                    | ReferenceGeneAnnotation
            ) | (OutputGroup::Download, FastqR1 | FastqR2 | FastqSingle | Sra)
                | (OutputGroup::Extract, FastqR1 | FastqR2 | FastqSingle)
                | (
                    OutputGroup::Preprocess,
                    FastqTrimmedR1 | FastqTrimmedR2 | FastqTrimmedSingle
                )
                | (OutputGroup::Quant, QuantAbundanceH5 | QuantAbundanceTsv)
                | (
                    OutputGroup::De,
                    Counts | NormalizedCounts | SizeFactors | Vst | VstRds | DeTable
                )
                | (
                    OutputGroup::Corr,
                    CorrEdges
                        | CorrDense
                        | CorrModules
                        | EnrichmentTable
                        | AdjustedMatrix
                        | SelectedMatrix
                )
        );
        return Ok(accepted.then(|| record.kind.as_str().into()));
    }
    // The original complete seal, not a filename convention, grants ownership.
    // Preserve unregistered correlation data as auxiliary; do not promote its
    // scientific type or extend the frozen public artifact registry.
    Ok((seal.head.output_group == OutputGroup::Corr
        && Path::new(&file.path).starts_with(seal.head.payload_path.join("corr"))
        && Path::new(&file.path)
            .extension()
            .is_some_and(|e| matches!(e.to_str(), Some("h5" | "tsv" | "csv"))))
    .then(|| "SEALED_AUXILIARY".into()))
}

pub(crate) fn overlay_record(
    conn: &Connection,
    database: &Path,
    record: &mut ArtifactRecord,
    maximum: usize,
) -> Result<()> {
    let Some(association) =
        load_path_bounded(conn, database, &record.project_id, &record.path, maximum)?
    else {
        return Ok(());
    };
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
