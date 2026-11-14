//! Bounded separate intents. Their absence is not global ownership absence proof.
use super::*;
use rusqlite::Connection;
pub(in crate::generations::representations) const MAX_DESCRIPTOR: usize = 64 * 1024;

pub(in crate::generations::representations) fn table_available(conn: &Connection) -> Result<bool> {
    let present:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM sqlite_master WHERE type='table' AND name='generation_shared_representations')",[],|r|r.get(0))?;
    let required:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM schema_migrations WHERE version='0025_shared_representations')",[],|r|r.get(0))?;
    if present != required {
        bail!("shared representation catalog and migration authority differ");
    }
    Ok(present)
}
pub(in crate::generations::representations) fn encoded_bytes(conn: &Connection) -> Result<u64> {
    if !table_available(conn)? {
        return Ok(0);
    }
    let bytes:i64=conn.query_row("SELECT COALESCE(SUM(2048+octet_length(project_id)+octet_length(generation_id)+octet_length(operation_id)+octet_length(descriptor_json)+octet_length(descriptor_sha256)+octet_length(state)),0) FROM generation_shared_representations",[],|r|r.get(0))?;
    Ok(bytes.try_into()?)
}
pub(super) fn cell(
    row: &rusqlite::Row<'_>,
    index: usize,
    limit: usize,
) -> rusqlite::Result<String> {
    let text = row
        .get_ref(index)?
        .as_str()
        .map_err(|_| rusqlite::Error::InvalidQuery)?;
    if text.len() > limit {
        return Err(rusqlite::Error::FromSqlConversionFailure(
            index,
            rusqlite::types::Type::Text,
            std::io::Error::other("shared representation metadata exceeds its admitted envelope")
                .into(),
        ));
    }
    Ok(text.into())
}
pub(in crate::generations::representations) fn load(
    conn: &Connection,
    database: &Path,
    project: &str,
    operation: &str,
    limit: usize,
) -> Result<Option<Association>> {
    load_inner(conn, database, project, operation, limit, true)
}

/// Catalog consistency can be checked before filtering without probing an
/// unrelated store's availability. Actual selection still validates locations.
pub(in crate::generations::representations) fn load_metadata(
    conn: &Connection,
    database: &Path,
    project: &str,
    operation: &str,
    limit: usize,
) -> Result<Option<Association>> {
    load_inner(conn, database, project, operation, limit, false)
}

fn load_inner(
    conn: &Connection,
    database: &Path,
    project: &str,
    operation: &str,
    limit: usize,
    locations: bool,
) -> Result<Option<Association>> {
    if !table_available(conn)? {
        return Ok(None);
    }
    let row=conn.query_row("SELECT generation_id,operation_id,descriptor_json,descriptor_sha256,state FROM generation_shared_representations WHERE project_id=?1 AND operation_id=?2",params![project,operation],|r|Ok((cell(r,0,36)?,cell(r,1,36)?,cell(r,2,limit.min(MAX_DESCRIPTOR))?,cell(r,3,64)?,cell(r,4,16)?))).optional()?;
    let Some((generation, operation, json, digest, state)) = row else {
        return Ok(None);
    };
    if super::super::catalog::digest(&json) != digest {
        bail!("shared representation descriptor checksum changed");
    }
    let descriptor: SharedRepresentation = serde_json::from_str(&json)?;
    if descriptor.schema_version != 1
        || descriptor.generation_id != generation
        || descriptor.operation_id != operation
        || uuid::Uuid::parse_str(&generation).is_err()
        || uuid::Uuid::parse_str(&operation).is_err()
        || !valid_sha256(&descriptor.local_descriptor_sha256)
        || chrono::DateTime::parse_from_rfc3339(&descriptor.created_at).is_err()
        || !descriptor.shared_root.is_absolute()
        || (locations && canonical_missing_path(&descriptor.shared_root)? != descriptor.shared_root)
        || !matches!(state.as_str(), "PREPARED" | "COMMITTED")
    {
        bail!("invalid shared representation identity");
    }
    let local = super::super::catalog::load(conn, database, project, &operation, limit)?
        .context("shared representation lost its mandatory local conversion")?;
    if local.state != "COMMITTED"
        || descriptor.generation_id != local.descriptor.source.head.generation_id
        || descriptor.local_descriptor_sha256 != local.digest
        || descriptor.derived != local.descriptor.conversion.derived
    {
        bail!("shared representation differs from its original local conversion");
    }
    Ok(Some(Association {
        descriptor,
        digest,
        state,
    }))
}
pub(in crate::generations::representations) fn generation_rows(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    limit: usize,
) -> Result<Vec<Association>> {
    if !table_available(conn)? {
        return Ok(Vec::new());
    }
    let bytes:i64=conn.query_row("SELECT COALESCE(SUM(2048+octet_length(descriptor_json)),0) FROM generation_shared_representations WHERE project_id=?1 AND generation_id=?2",params![project,generation],|r|r.get(0))?;
    if u64::try_from(bytes)? > limit as u64 {
        bail!("shared representation generation exceeds its admitted metadata allowance");
    }
    let ids=conn.prepare("SELECT operation_id FROM generation_shared_representations WHERE project_id=?1 AND generation_id=?2 ORDER BY operation_id")?.query_map(params![project,generation],|r|cell(r,0,36))?.collect::<std::result::Result<Vec<_>,_>>()?;
    ids.into_iter()
        .map(|id| {
            load(conn, database, project, &id, limit)?
                .context("shared representation intent disappeared")
        })
        .collect()
}
