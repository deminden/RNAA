use super::*;
use crate::ArtifactRecord;
use crate::generations::retained_views::catalog;
use rusqlite::OpenFlags;
fn shared_path_matches(store: &SharedStore, path: Option<&str>, sha: &str) -> Result<bool> {
    let Some(path) = path else {
        return Ok(false);
    };
    Ok(Path::new(path).is_absolute()
        && crate::generations::canonical_missing_path(Path::new(path))? == store.blob_path(sha)?)
}

/// Ownership of a shared blob by a project artifact.
#[derive(Clone)]
pub(super) struct Owner {
    pub sha256: String,
    pub project_db: String,
    pub project_id: String,
    pub artifact_path: String,
    pub state: String,
    pub generation_id: Option<String>,
}
impl Owner {
    pub(super) fn incoming(
        db: &Database,
        source: &Path,
        sha: &str,
        generation_id: Option<String>,
    ) -> Result<Self> {
        Ok(Self {
            sha256: sha.into(),
            project_db: fs::canonicalize(db.path())?.display().to_string(),
            project_id: db.project_id().into(),
            artifact_path: source.display().to_string(),
            state: "PREPARED".into(),
            generation_id,
        })
    }
}
pub(super) enum Proof {
    Present(Option<String>),
    Absent,
}

pub(super) fn reserve_owner(conn: &Connection, owner: &Owner) -> Result<()> {
    if owner.state != "PREPARED" {
        bail!("incoming shared owner must be prepared");
    }
    conn.execute(
        "INSERT INTO owners(sha256,project_db,project_id,artifact_path,state,created_at,generation_id)
         VALUES (?1,?2,?3,?4,'PREPARED',?5,?6) ON CONFLICT DO NOTHING",
        params![owner.sha256,owner.project_db,owner.project_id,owner.artifact_path,now_rfc3339(),owner.generation_id],
    )?;
    let same: bool = conn.query_row(
        "SELECT generation_id IS ?5 OR generation_id IS NULL
         FROM owners WHERE sha256=?1 AND project_db=?2 AND project_id=?3 AND artifact_path=?4",
        params![
            owner.sha256,
            owner.project_db,
            owner.project_id,
            owner.artifact_path,
            owner.generation_id
        ],
        |row| row.get(0),
    )?;
    if !same {
        bail!("existing global owner has a different publication generation");
    }
    Ok(())
}

pub(super) fn source_generation(db: &Database, source: &Path) -> Result<Option<(String, bool)>> {
    let source = fs::canonicalize(source)?;
    let root = fs::canonicalize(
        db.path()
            .parent()
            .context("shared owner has no project root")?,
    )?;
    let managed = root.join(".rnaa_generations");
    let Ok(relative) = source.strip_prefix(managed) else {
        return Ok(None);
    };
    let generation = relative
        .components()
        .next()
        .context("managed shared source has no generation")?
        .as_os_str()
        .to_str()
        .context("invalid managed generation identity")?
        .to_string();
    let (payload, building_download) = db
        .read(|connection| {
            Ok(connection.query_row(
                "SELECT payload_path, output_group='download' AND state='BUILDING'
             FROM artifact_generations WHERE project_id=?1 AND generation_id=?2",
                params![db.project_id(), generation],
                |row| Ok((db.inspection_text(row, 0)?, row.get(1)?)),
            )?)
        })
        .context("managed shared source has no project generation")?;
    if !source.starts_with(payload) {
        bail!("shared source differs from its project generation");
    }
    Ok(Some((generation, building_download)))
}

/// Read a consistent project snapshot without creating/migrating/recovering it.
/// Missing, substituted, busy or corrupt project catalogs are errors, never proof
/// that their last known ownership can be discarded.
pub(super) fn prove(store: &SharedStore, owner: &Owner) -> Result<Proof> {
    if !matches!(owner.state.as_str(), "PREPARED" | "COMMITTED") {
        bail!("shared owner state is unknown; retain its ownership");
    }
    let expected_bytes: u64 = store.connection()?.query_row(
        "SELECT bytes FROM blobs WHERE sha256=?1",
        [&owner.sha256],
        |row| read_u64(row, 0),
    )?;
    let mut connection = Connection::open_with_flags(
        &owner.project_db,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
    )?;
    connection.busy_timeout(Duration::from_secs(5))?;
    Database::require_current_schema(&connection)?;
    // Discover a possible completed input purge without retaining a snapshot.
    // Reopen after immediate project exclusion so maintenance cannot complete
    // between the SQL snapshot and the filesystem absence proof.
    let input_pin = if has_input_purge(&connection, owner)? {
        let pin =
            crate::generations::GenerationStorePin::try_acquire(Path::new(&owner.project_db))?
                .context("project input maintenance is busy; retain shared ownership")?;
        drop(connection);
        connection = Connection::open_with_flags(
            &owner.project_db,
            OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
        )?;
        connection.busy_timeout(Duration::from_secs(5))?;
        Some(pin)
    } else {
        None
    };
    Database::with_existing_read_snapshot(
        Path::new(&owner.project_db),
        &owner.project_id,
        connection,
        |db| {
            db.read(|transaction| {
                Database::require_current_schema(transaction)?;
                let project: bool = transaction.query_row(
                    "SELECT (SELECT COUNT(*) FROM projects)=1 AND EXISTS(SELECT 1 FROM projects WHERE project_id=?1)",
                    [&owner.project_id], |row| row.get(0),
                )?;
                if !project { bail!("shared owner project identity changed"); }
                Ok(())
            })?;
            let has_purge = db.read(|conn| has_input_purge(conn, owner))?;
            if has_purge && input_pin.is_none() {
                bail!("input purge changed during ownership inspection; retain and retry");
            }
            let purged_input = has_purge
                && db.shared_input_file_purged(
                    owner.generation_id.as_deref().unwrap(),
                    &owner.artifact_path,
                    &owner.sha256,
                    expected_bytes,
                    &store.blob_path(&owner.sha256)?,
                )?;
            db.read(|transaction| {
                prove_snapshot(store, owner, expected_bytes, transaction, purged_input)
            })
        },
    )
}

fn has_input_purge(connection: &Connection, owner: &Owner) -> Result<bool> {
    Ok(owner.generation_id.is_some()
        && connection.query_row(
            "SELECT EXISTS(SELECT 1 FROM file_trash WHERE project_id=?1 AND canonical_source=?2 AND state='PURGED')",
            params![owner.project_id,owner.artifact_path], |row| row.get::<_,bool>(0),
        )?)
}

fn prove_snapshot(
    store: &SharedStore,
    owner: &Owner,
    expected_bytes: u64,
    transaction: &Connection,
    purged_input: bool,
) -> Result<Proof> {
    if let Some(generation) = &owner.generation_id {
        if let Some(proof) = prove_generation_owner(
            store,
            owner,
            generation,
            expected_bytes,
            transaction,
            purged_input,
        )? {
            return Ok(proof);
        }
    } else if let Some(generation) =
        find_registered_generation(store, owner, expected_bytes, transaction)?
    {
        return Ok(Proof::Present(Some(generation)));
    }
    prove_active_owner(store, owner, expected_bytes, transaction)
}

fn matches_registration(
    store: &SharedStore,
    owner: &Owner,
    expected_bytes: u64,
    artifacts: &str,
) -> Result<bool> {
    for record in serde_json::from_str::<Vec<ArtifactRecord>>(artifacts)? {
        if record.project_id == owner.project_id
            && record.path == owner.artifact_path
            && blob_digest(record.blob_id.as_deref()) == Some(owner.sha256.as_str())
            && record.checksum_type == "sha256"
            && record.checksum == owner.sha256
            && record.bytes == expected_bytes
            && shared_path_matches(store, record.shared_path.as_deref(), &owner.sha256)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn blob_digest(id: Option<&str>) -> Option<&str> {
    id?.strip_prefix("sha256:")
}

fn prove_generation_owner(
    store: &SharedStore,
    owner: &Owner,
    generation: &str,
    expected_bytes: u64,
    transaction: &Connection,
    purged_input: bool,
) -> Result<Option<Proof>> {
    let (state, artifacts): (String, Option<String>) = transaction.query_row(
        "SELECT state,artifacts_json FROM artifact_generations WHERE project_id=?1 AND generation_id=?2",
        params![owner.project_id,generation],
        |row| Ok((row.get(0)?,row.get(1)?)),
    ).context("shared generation ownership witness is missing")?;
    let registered = match &artifacts {
        Some(json) => matches_registration(store, owner, expected_bytes, json)?,
        None => false,
    };
    let association = catalog::load_bounded(
        transaction,
        Path::new(&owner.project_db),
        &owner.project_id,
        Some(generation),
        &owner.artifact_path,
        catalog::MAX_OWNER_DOCUMENT,
    )?;
    let migrated = association.as_ref().is_some_and(|a| {
        a.state == "COMMITTED"
            && a.descriptor.file.checksum == owner.sha256
            && a.descriptor.file.bytes == expected_bytes
            && a.descriptor.shared_root == store.root()
    });
    if owner.state == "COMMITTED" && !registered && !migrated {
        bail!("committed shared generation ownership changed without a retirement receipt");
    }
    if verified_retirement(owner, generation, artifacts.as_deref(), transaction)? {
        return Ok(Some(Proof::Absent));
    }
    if state == "COMMITTED" && (registered || migrated) {
        return Ok(Some(if purged_input {
            Proof::Absent
        } else {
            Proof::Present(Some(generation.to_owned()))
        }));
    }
    Ok(None)
}

fn verified_retirement(
    owner: &Owner,
    generation: &str,
    artifacts: Option<&str>,
    transaction: &Connection,
) -> Result<bool> {
    let retirement: Option<(String, String, String)> = transaction
        .query_row(
            "SELECT state,inventory_sha256,artifacts_sha256 FROM generation_retirements
             WHERE generation_id=?1 AND project_id=?2",
            params![generation, owner.project_id],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
        )
        .optional()?;
    let Some((retired, inventory_hash, artifacts_hash)) = retirement else {
        return Ok(false);
    };
    if retired != "PURGED" {
        return Ok(false);
    }
    let active: bool = transaction.query_row(
        "SELECT EXISTS(SELECT 1 FROM generation_heads WHERE generation_id=?1)
         OR EXISTS(SELECT 1 FROM reference_selection WHERE generation_id=?1)
         OR EXISTS(SELECT 1 FROM generation_keeps WHERE generation_id=?1)
         OR EXISTS(SELECT 1 FROM artifacts WHERE project_id=?2 AND path=?3)",
        params![generation, owner.project_id, owner.artifact_path],
        |row| row.get(0),
    )?;
    if active {
        bail!("purged generation still has active project references");
    }
    use sha2::{Digest, Sha256};
    let inventory: String = transaction.query_row(
        "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
        [generation],
        |row| row.get(0),
    )?;
    if hex::encode(Sha256::digest(inventory.as_bytes())) != inventory_hash
        || artifacts
            .is_none_or(|json| hex::encode(Sha256::digest(json.as_bytes())) != artifacts_hash)
    {
        bail!("shared ownership retirement receipt differs from its generation");
    }
    Ok(true)
}

fn find_registered_generation(
    store: &SharedStore,
    owner: &Owner,
    expected_bytes: u64,
    transaction: &Connection,
) -> Result<Option<String>> {
    let mut query = transaction.prepare(
        "SELECT generation_id,artifacts_json FROM artifact_generations
         WHERE project_id=?1 AND state='COMMITTED'",
    )?;
    let rows = query.query_map([&owner.project_id], |row| {
        Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?))
    })?;
    for row in rows {
        let (generation, artifacts) = row?;
        if matches_registration(store, owner, expected_bytes, &artifacts)? {
            return Ok(Some(generation));
        }
    }
    Ok(None)
}

fn prove_active_owner(
    store: &SharedStore,
    owner: &Owner,
    expected_bytes: u64,
    transaction: &Connection,
) -> Result<Proof> {
    struct ActiveBlob {
        id: Option<String>,
        kind: String,
        hash: String,
        path: Option<String>,
        bytes: u64,
    }
    let active:Option<ActiveBlob>=transaction.query_row(
        "SELECT blob_id,checksum_type,checksum,shared_path,bytes FROM artifacts WHERE project_id=?1 AND path=?2",
        params![owner.project_id,owner.artifact_path],|row|Ok(ActiveBlob{id:row.get(0)?,kind:row.get(1)?,hash:row.get(2)?,path:row.get(3)?,bytes:read_u64(row,4)?})).optional()?;
    if let Some(active) = active
        && blob_digest(active.id.as_deref()) == Some(owner.sha256.as_str())
    {
        if active.kind != "sha256"
            || active.hash != owner.sha256
            || active.bytes != expected_bytes
            || !shared_path_matches(store, active.path.as_deref(), &owner.sha256)?
        {
            bail!("active shared ownership metadata differs from its blob");
        }
        return Ok(Proof::Present(owner.generation_id.clone()));
    }
    if owner.state == "COMMITTED" && owner.generation_id.is_some() {
        bail!("committed shared generation ownership changed without a retirement receipt");
    }
    Ok(Proof::Absent)
}

pub(super) fn owners(connection: &Connection, sha256: &str) -> Result<Vec<Owner>> {
    connection.query_collect(
        "SELECT project_db,project_id,artifact_path,state,generation_id
         FROM owners WHERE sha256=?1 ORDER BY project_db,artifact_path",
        [sha256],
        |row| {
            Ok(Owner {
                sha256: sha256.into(),
                project_db: row.get(0)?,
                project_id: row.get(1)?,
                artifact_path: row.get(2)?,
                state: row.get(3)?,
                generation_id: row.get(4)?,
            })
        },
    )
}

impl SharedStore {
    pub(super) fn reconcile_owners(&self, sha256: &str, apply: bool) -> Result<(u64, Vec<String>)> {
        let connection = self.connection()?;
        let mut present = 0;
        let mut errors = Vec::new();
        for owner in owners(&connection, sha256)? {
            let proof = prove(self, &owner);
            match proof {
                Ok(Proof::Present(generation)) => {
                    present += 1;
                    if apply {
                        connection.execute("UPDATE owners SET state='COMMITTED',generation_id=?1 WHERE sha256=?2 AND project_db=?3 AND project_id=?4 AND artifact_path=?5",
                        params![generation,sha256,owner.project_db,owner.project_id,owner.artifact_path])?;
                    }
                }
                Ok(Proof::Absent) => {
                    if apply {
                        connection.execute("DELETE FROM owners WHERE sha256=?1 AND project_db=?2 AND project_id=?3 AND artifact_path=?4",params![sha256,owner.project_db,owner.project_id,owner.artifact_path])?;
                    }
                }
                Err(error) => {
                    present += 1;
                    errors.push(format!("{}: {error:#}", owner.project_db));
                }
            }
        }
        Ok((present, errors))
    }
}
