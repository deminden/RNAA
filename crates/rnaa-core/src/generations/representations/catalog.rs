//! Bounded operational descriptors, never an overlay on scientific artifacts.
use super::*;
use rusqlite::Connection;
use sha2::{Digest, Sha256};

pub(crate) const MAX_DESCRIPTOR: usize = 128 * 1024;
pub(crate) const MAX_CATALOG: usize = 64 * 1024 * 1024;
pub(super) fn digest(bytes: impl AsRef<[u8]>) -> String {
    hex::encode(Sha256::digest(bytes.as_ref()))
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PublishedRepresentation {
    pub(super) schema_version: u32,
    pub(super) operation_id: String,
    pub(super) created_at: String,
    pub(super) encoder_key: String,
    pub(super) source: RepresentationSourceProof,
    pub(super) conversion: ConversionReceipt,
    pub(super) executable: ManifestArtifact,
}
impl PublishedRepresentation {
    pub fn operation_id(&self) -> &str {
        &self.operation_id
    }
    pub fn source(&self) -> &RepresentationSourceProof {
        &self.source
    }
    pub fn conversion(&self) -> &ConversionReceipt {
        &self.conversion
    }
    pub fn executable(&self) -> &ManifestArtifact {
        &self.executable
    }
    pub(super) fn directory(&self) -> PathBuf {
        self.source
            .head
            .payload_path
            .parent()
            .unwrap()
            .join("representations")
            .join(&self.operation_id)
    }
    pub(super) fn validate(
        &self,
        conn: &Connection,
        database: &Path,
        project: &str,
        limit: usize,
    ) -> Result<()> {
        if self.schema_version != 1
            || self.source.schema_version != 1
            || self.source.project_id != project
            || uuid::Uuid::parse_str(&self.operation_id).is_err()
            || uuid::Uuid::parse_str(&self.source.head.generation_id).is_err()
            || chrono::DateTime::parse_from_rfc3339(&self.created_at).is_err()
            || self.executable.kind != "REPRESENTATION_CONVERTER_EXECUTABLE"
            || self.executable.checksum_type != "sha256"
            || !valid_sha256(&self.executable.checksum)
            || self.executable.bytes == 0
        {
            bail!("invalid representation descriptor identity");
        }
        validate_conversion(&self.source, &self.conversion)?;
        if encoder_key(&self.conversion, &self.executable)? != self.encoder_key {
            bail!("representation encoder identity changed");
        }
        let root = fs::canonicalize(
            database
                .parent()
                .context("representation project has no root")?,
        )?;
        let payload = root
            .join(".rnaa_generations")
            .join(&self.source.head.generation_id)
            .join("payload");
        if self.source.head.payload_path != payload
            || Path::new(&self.source.seal_file.path) != payload.parent().unwrap().join("seal.json")
            || Path::new(&self.conversion.derived.path) != self.directory().join("values.h5")
        {
            bail!("representation paths differ from their owned generation namespace");
        }
        let (inventory, registry) = retained_views::catalog::documents(
            conn,
            project,
            &self.source.head.generation_id,
            limit,
        )?;
        if digest(&inventory) != self.source.inventory_sha256
            || digest(&registry) != self.source.registry_sha256
        {
            bail!("representation original generation authority changed");
        }
        let seal: Seal = serde_json::from_str(&inventory)?;
        let records: Vec<ArtifactRecord> = serde_json::from_str(&registry)?;
        let same = |file: &ManifestArtifact, witness: &ManifestArtifact| {
            file.path == witness.path
                && file.bytes == witness.bytes
                && file.checksum_type == witness.checksum_type
                && file.checksum == witness.checksum
        };
        if seal.head != self.source.head
            || !seal.files.iter().any(|f| same(f, &self.source.source))
            || !seal.files.iter().any(|f| same(f, &self.source.producer))
            || !records.iter().any(|r| {
                r.project_id == project
                    && r.path == self.source.source.path
                    && r.kind.as_str() == self.source.source.kind
                    && r.bytes == self.source.source.bytes
                    && r.checksum_type == self.source.source.checksum_type
                    && r.checksum == self.source.source.checksum
            })
        {
            bail!("representation source differs from its original sealed registration");
        }
        let coherent:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM artifact_generations WHERE project_id=?1 AND generation_id=?2 AND output_group=?3 AND stage=?4 AND subject=?5 AND attempt_id=?6 AND payload_path=?7 AND request_sha256=?8 AND state='COMMITTED')",params![project,seal.head.generation_id,seal.head.output_group.as_str(),seal.head.stage,seal.head.subject,seal.head.attempt_id,seal.head.payload_path.to_string_lossy(),seal.head.request_sha256],|r|r.get(0))?;
        if !coherent {
            bail!("representation original sealed head changed");
        }
        Ok(())
    }
}

pub(super) fn validate_conversion(
    source: &RepresentationSourceProof,
    receipt: &ConversionReceipt,
) -> Result<()> {
    let kind = match source.source.kind.as_str() {
        "ABUNDANCE_TSV" => ConversionKind::Quant,
        "COUNTS" => ConversionKind::Counts,
        "NORM_COUNTS" | "VST" | "ADJUSTED_MATRIX" | "SELECTED_MATRIX" => ConversionKind::Expression,
        "CORR_DENSE" => ConversionKind::DenseCorrelation,
        "DE_TABLE" => ConversionKind::DeResults,
        "SIZE_FACTORS" => ConversionKind::SizeFactors,
        _ => bail!("original role has no retained representation contract"),
    };
    let derived_kind = if kind == ConversionKind::Quant {
        "ABUNDANCE_H5"
    } else {
        source.source.kind.as_str()
    };
    if receipt.contract != "rnaa-retained-text-to-hdf5-v1"
        || receipt.source != source.source
        || receipt.kind != kind
        || receipt.derived.kind != derived_kind
        || receipt.derived.checksum_type != "sha256"
        || !valid_sha256(&receipt.derived.checksum)
        || !valid_sha256(&receipt.semantic_sha256)
        || !valid_sha256(&receipt.dependency_lock_sha256)
        || !valid_sha256(&receipt.converter_build_sha256)
        || receipt.converter_version.is_empty()
        || receipt.converter_version.len() > 128
        || receipt.rows == 0
        || receipt.columns == 0
        || receipt.derived.bytes == 0
        || receipt.annotated != (source.layout == RepresentationTextLayout::GeneAnnotations)
    {
        bail!("conversion receipt differs from its authenticated original contract");
    }
    Ok(())
}
pub(super) fn encoder_key(
    receipt: &ConversionReceipt,
    executable: &ManifestArtifact,
) -> Result<String> {
    Ok(digest(serde_json::to_vec(&(
        "rnaa-representation-encoder-v1",
        &receipt.contract,
        &receipt.converter_version,
        &receipt.dependency_lock_sha256,
        &receipt.converter_build_sha256,
        &executable.checksum,
        executable.bytes,
        receipt.kind,
        &receipt.source.checksum,
        receipt.source.bytes,
        &receipt.semantic_sha256,
        receipt.rows,
        receipt.columns,
        receipt.annotated,
    ))?))
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct FileIdentity {
    pub device: u64,
    pub inode: u64,
}
impl FileIdentity {
    pub fn capture(path: &Path, directory: bool) -> Result<Self> {
        let m = path.symlink_metadata()?;
        Self::from_metadata(&m, directory)
    }
    pub fn from_metadata(m: &fs::Metadata, directory: bool) -> Result<Self> {
        if m.file_type().is_symlink() || if directory { !m.is_dir() } else { !m.is_file() } {
            bail!("representation paths require real directories and regular files");
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::{MetadataExt, PermissionsExt};
            if directory && m.permissions().mode() & 0o077 != 0 {
                bail!("representation operation directory must remain private");
            }
            Ok(Self {
                device: m.dev(),
                inode: m.ino(),
            })
        }
        #[cfg(not(unix))]
        {
            bail!("representation publication requires a qualified Unix filesystem")
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Association {
    pub descriptor: PublishedRepresentation,
    pub digest: String,
    pub state: String,
    pub directory: Option<FileIdentity>,
    pub file: Option<FileIdentity>,
}
pub(crate) fn table_exists(conn: &Connection) -> Result<bool> {
    Ok(conn.query_row("SELECT EXISTS(SELECT 1 FROM sqlite_master WHERE type='table' AND name='generation_representations')",[],|r|r.get(0))?)
}
pub(crate) fn encoded_bytes(conn: &Connection) -> Result<u64> {
    if !table_exists(conn)? {
        return Ok(0);
    }
    let bytes:i64=conn.query_row("SELECT COALESCE(SUM(1024+octet_length(project_id)+octet_length(generation_id)+octet_length(source_path)+octet_length(encoder_key)+octet_length(operation_id)+octet_length(descriptor_json)+octet_length(descriptor_sha256)+octet_length(state)+COALESCE(octet_length(directory_identity_json),0)+COALESCE(octet_length(file_identity_json),0)),0) FROM generation_representations",[],|r|r.get(0))?;
    Ok(bytes.try_into()?)
}
fn cell(row: &rusqlite::Row<'_>, n: usize, max: usize) -> rusqlite::Result<String> {
    let value = row
        .get_ref(n)?
        .as_str()
        .map_err(|_| rusqlite::Error::InvalidQuery)?;
    if value.len() > max {
        return Err(rusqlite::Error::FromSqlConversionFailure(
            n,
            rusqlite::types::Type::Text,
            std::io::Error::other("representation metadata exceeds its admitted envelope").into(),
        ));
    }
    Ok(value.into())
}
fn identity_cell(row: &rusqlite::Row<'_>, n: usize) -> rusqlite::Result<Option<String>> {
    if matches!(row.get_ref(n)?, rusqlite::types::ValueRef::Null) {
        Ok(None)
    } else {
        cell(row, n, 256).map(Some)
    }
}
pub(super) fn load(
    conn: &Connection,
    database: &Path,
    project: &str,
    operation: &str,
    limit: usize,
) -> Result<Option<Association>> {
    if !table_exists(conn)? {
        return Ok(None);
    }
    let row=conn.query_row("SELECT generation_id,source_path,encoder_key,operation_id,descriptor_json,descriptor_sha256,state,directory_identity_json,file_identity_json FROM generation_representations WHERE project_id=?1 AND operation_id=?2",params![project,operation],|r|Ok((cell(r,0,36)?,cell(r,1,16*1024)?,cell(r,2,64)?,cell(r,3,36)?,cell(r,4,limit.min(MAX_DESCRIPTOR))?,cell(r,5,64)?,cell(r,6,16)?,identity_cell(r,7)?,identity_cell(r,8)?))).optional()?;
    let Some((generation, path, key, id, json, hash, state, dir, file)) = row else {
        return Ok(None);
    };
    if digest(&json) != hash {
        bail!("representation descriptor checksum changed");
    }
    let descriptor: PublishedRepresentation = serde_json::from_str(&json)?;
    if descriptor.source.head.generation_id != generation
        || descriptor.source.source.path != path
        || descriptor.encoder_key != key
        || descriptor.operation_id != id
    {
        bail!("representation catalog key differs from its descriptor");
    }
    descriptor.validate(conn, database, project, limit)?;
    let directory = dir.map(|s| serde_json::from_str(&s)).transpose()?;
    let file = file.map(|s| serde_json::from_str(&s)).transpose()?;
    if !matches!(
        (state.as_str(), &directory, &file),
        ("PREPARED", None, None) | ("WRITING" | "COMMITTED", Some(_), Some(_))
    ) {
        bail!("representation publication state is inconsistent");
    }
    Ok(Some(Association {
        descriptor,
        digest: hash,
        state,
        directory,
        file,
    }))
}
pub(super) fn find(
    conn: &Connection,
    database: &Path,
    project: &str,
    source: &RepresentationSourceProof,
    key: &str,
    limit: usize,
) -> Result<Option<Association>> {
    let operation=conn.query_row("SELECT operation_id FROM generation_representations WHERE project_id=?1 AND generation_id=?2 AND source_path=?3 AND encoder_key=?4",params![project,source.head.generation_id,source.source.path,key],|r|cell(r,0,36)).optional()?;
    operation
        .map(|op| {
            load(conn, database, project, &op, limit)?
                .context("representation operation disappeared")
        })
        .transpose()
}

pub(super) fn generation_rows(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    limit: usize,
) -> Result<Vec<Association>> {
    if !table_exists(conn)? {
        return Ok(Vec::new());
    }
    let size:i64=conn.query_row("SELECT COALESCE(SUM(2048+octet_length(descriptor_json)),0) FROM generation_representations WHERE project_id=?1 AND generation_id=?2",params![project,generation],|r|r.get(0))?;
    if u64::try_from(size)? > limit as u64 {
        bail!("representation generation metadata exceeds its admitted envelope");
    }
    let ids=conn.prepare("SELECT operation_id FROM generation_representations WHERE project_id=?1 AND generation_id=?2 ORDER BY operation_id")?.query_map(params![project,generation],|r|cell(r,0,36))?.collect::<std::result::Result<Vec<_>,_>>()?;
    ids.into_iter()
        .map(|id| {
            load(conn, database, project, &id, limit)?
                .context("representation operation disappeared")
        })
        .collect()
}
pub(crate) fn snapshot_cell(row: &rusqlite::Row<'_>, n: usize) -> rusqlite::Result<Option<String>> {
    if matches!(row.get_ref(n)?, rusqlite::types::ValueRef::Null) {
        Ok(None)
    } else {
        cell(row, n, MAX_CATALOG).map(Some)
    }
}
