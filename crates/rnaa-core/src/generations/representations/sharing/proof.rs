//! Read-only ownership evidence: pending intents hold; verified purge releases.
use super::*;
use rusqlite::Connection;
pub(crate) struct OwnershipClaim<'a> {
    pub database: &'a Path,
    pub project: &'a str,
    pub artifact: &'a str,
    pub generation: Option<&'a str>,
    pub descriptor_sha256: &'a str,
    pub blob_sha256: &'a str,
    pub bytes: u64,
    pub shared_root: &'a Path,
    pub committed: bool,
}
pub(crate) enum OwnershipProof {
    Present,
    Pending,
    Purged,
}
pub(crate) fn prove_ownership(
    conn: &Connection,
    claim: &OwnershipClaim<'_>,
) -> Result<OwnershipProof> {
    let root = fs::canonicalize(
        claim
            .database
            .parent()
            .context("shared representation owner root missing")?,
    )?;
    let source = Path::new(claim.artifact);
    let managed = root.join(".rnaa_generations");
    let relative = source
        .strip_prefix(&managed)
        .context("derived owner is outside its project namespace")?;
    let mut parts = relative.components();
    let generation = parts
        .next()
        .and_then(|c| c.as_os_str().to_str())
        .context("derived owner generation missing")?;
    if parts
        .next()
        .is_none_or(|c| c.as_os_str() != "representations")
    {
        bail!("derived owner namespace changed");
    }
    let operation = parts
        .next()
        .and_then(|c| c.as_os_str().to_str())
        .context("derived owner operation missing")?;
    if parts.next().is_none_or(|c| c.as_os_str() != "values.h5")
        || parts.next().is_some()
        || claim.generation != Some(generation)
        || uuid::Uuid::parse_str(generation).is_err()
        || uuid::Uuid::parse_str(operation).is_err()
    {
        bail!("derived owner differs from its exact recorded namespace");
    }
    let share = catalog::load(
        conn,
        claim.database,
        claim.project,
        operation,
        super::super::catalog::MAX_CATALOG,
    )?
    .context("mandatory representation sharing intent is missing; retain owner")?;
    if share.digest != claim.descriptor_sha256
        || share.descriptor.shared_root != claim.shared_root
        || share.descriptor.derived.path != claim.artifact
        || share.descriptor.derived.checksum_type != "sha256"
        || share.descriptor.derived.checksum != claim.blob_sha256
        || share.descriptor.derived.bytes != claim.bytes
    {
        bail!("global representation owner differs from its mandatory project intent");
    }
    let local = super::super::catalog::load(
        conn,
        claim.database,
        claim.project,
        operation,
        super::super::catalog::MAX_CATALOG,
    )?
    .context("mandatory local representation descriptor is missing; retain owner")?;
    let retired=conn.query_row("SELECT state,inventory_sha256,artifacts_sha256,representations_json FROM generation_retirements WHERE project_id=?1 AND generation_id=?2",params![claim.project,generation],|r|Ok((catalog::cell(r,0,16)?,catalog::cell(r,1,64)?,catalog::cell(r,2,64)?,super::super::catalog::snapshot_cell(r,3)?))).optional()?;
    if share.state != "COMMITTED" {
        if claim.committed || retired.is_some() {
            bail!(
                "pending representation sharing has inconsistent committed or retirement ownership"
            );
        }
        return Ok(OwnershipProof::Pending);
    }
    if let Some((state, inventory, registry, snapshot)) = retired
        && state == "PURGED"
    {
        if inventory != local.descriptor.source.inventory_sha256
            || registry != local.descriptor.source.registry_sha256
        {
            bail!("representation purge receipt differs from its original scientific authority");
        }
        let active:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM generation_heads WHERE generation_id=?1) OR EXISTS(SELECT 1 FROM reference_selection WHERE generation_id=?1) OR EXISTS(SELECT 1 FROM generation_keeps WHERE generation_id=?1) OR EXISTS(SELECT 1 FROM artifacts a JOIN generation_files f ON a.path=f.path WHERE f.generation_id=?1 AND a.project_id=?2)",params![generation,claim.project],|r|r.get(0))?;
        if active {
            bail!("purged representation generation retains active project references");
        }
        super::super::retention::verify_snapshot(
            conn,
            claim.database,
            claim.project,
            generation,
            snapshot.as_deref(),
        )?;
        return Ok(OwnershipProof::Purged);
    }
    Ok(OwnershipProof::Present)
}
