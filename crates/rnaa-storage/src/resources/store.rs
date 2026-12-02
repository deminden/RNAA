use super::{AdmissionWait, OwnerFileIdentity, PoolSnapshot, ReservationSnapshot, files};
use crate::db::{Connection, PooledConnection};
use anyhow::{Context, Result, bail};
use rusqlite::OptionalExtension;
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
    sync::Arc,
    time::Duration,
};

#[derive(Clone)]
pub struct ResourcePool {
    pub(super) root: PathBuf,
    pub(super) memory_pressure: Option<Arc<dyn Fn() -> Result<bool> + Send + Sync>>,
}

impl std::fmt::Debug for ResourcePool {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        out.debug_struct("ResourcePool")
            .field("root", &self.root)
            .finish_non_exhaustive()
    }
}
pub(super) struct Catalog {
    pub connection: PooledConnection,
    _guard: File,
}
struct Reclaimed {
    path: PathBuf,
    file: File,
    identity: OwnerFileIdentity,
}
impl ResourcePool {
    pub fn open(root: &Path) -> Result<Self> {
        let mut builder = fs::DirBuilder::new();
        builder.recursive(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(root)?;
        let pool = Self {
            root: fs::canonicalize(root)?,
            memory_pressure: None,
        };
        let owners = pool.root.join("owners");
        if let Ok(metadata) = owners.symlink_metadata()
            && (!metadata.is_dir() || metadata.file_type().is_symlink())
        {
            bail!("resource owner directory must not be a symlink");
        }
        builder.create(&owners)?;
        pool.catalog()?;
        Ok(pool)
    }
    pub fn root(&self) -> &Path {
        &self.root
    }

    // Dropping another claim takes the pool lock. Call only after releasing it.
    pub(super) fn relieve_memory_pressure(&self, wait: &AdmissionWait) -> Result<bool> {
        match (&self.memory_pressure, wait.resource) {
            (Some(relieve), "memory") => relieve(),
            _ => Ok(false),
        }
    }

    pub(super) fn catalog(&self) -> Result<Catalog> {
        let catalog = self.lock_catalog()?;
        require_catalog_version(catalog_version(&catalog.connection)?)?;
        Ok(catalog)
    }

    fn lock_catalog(&self) -> Result<Catalog> {
        let guard = files::exclusive(&self.root.join("catalog.lock"))?;
        let path = self.root.join("reservations.sqlite");
        if let Ok(metadata) = path.symlink_metadata()
            && (!metadata.is_file() || metadata.file_type().is_symlink())
        {
            bail!("resource catalog must be a regular file");
        }
        let connection = PooledConnection::take_with(&path, open_catalog)?;
        Ok(Catalog {
            connection,
            _guard: guard,
        })
    }

    pub(super) fn owner_path(&self, id: &str) -> Result<PathBuf> {
        let parsed = uuid::Uuid::parse_str(id)
            .context("resource catalog has an invalid reservation identity")?;
        if parsed.to_string() != id {
            bail!("resource reservation identity is not canonical");
        }
        let owners = self.root.join("owners");
        let metadata = owners.symlink_metadata()?;
        if !metadata.is_dir() || metadata.file_type().is_symlink() {
            bail!("resource owner directory changed; ownership records are held");
        }
        Ok(owners.join(format!("{id}.lock")))
    }
    /// Commit any reclamation together with the caller's reservation changes.
    /// Keep the catalog lock through post-commit cleanup of old lock paths.
    pub(super) fn with_live_rows<T>(
        &self,
        catalog: &Catalog,
        operation: impl FnOnce(&Connection, Vec<ReservationSnapshot>) -> Result<T>,
    ) -> Result<T> {
        let transaction = catalog
            .connection
            .begin(rusqlite::TransactionBehavior::Deferred)?;
        let (live, reclaimed) = self.live_rows(&transaction)?;
        let result = operation(&transaction, live)?;
        transaction.commit()?;
        self.clean_reclaimed(reclaimed);
        Ok(result)
    }

    /// Never infer an owner's death from a clock or a process identifier.
    fn live_rows(
        &self,
        connection: &Connection,
    ) -> Result<(Vec<ReservationSnapshot>, Vec<Reclaimed>)> {
        let rows = connection
            .prepare_cached(
                "SELECT reservation_id,descriptor_json FROM reservations ORDER BY reservation_id",
            )?
            .query_and_then([], |row| -> Result<_> {
                let id = row.get_ref(0)?.as_str()?;
                let snapshot: ReservationSnapshot = serde_json::from_str(row.get_ref(1)?.as_str()?)
                    .context("resource reservation descriptor is corrupt")?;
                if snapshot.reservation_id != id {
                    bail!("resource reservation descriptor identity differs from its catalog key");
                }
                Ok(snapshot)
            })?
            .collect::<Result<Vec<_>>>()?;
        let mut live = Vec::new();
        let mut reclaimed = Vec::new();
        for row in rows {
            let id = &row.reservation_id;
            let path = self.owner_path(id)?;
            match files::try_owner(&path, row.owner_file_identity).with_context(|| {
                format!(
                    "cannot establish ownership of resource reservation {id}; its record is held"
                )
            })? {
                Some(file) => {
                    connection
                        .execute_cached("DELETE FROM reservations WHERE reservation_id=?1", [id])?;
                    reclaimed.push(Reclaimed {
                        path,
                        file,
                        identity: row.owner_file_identity,
                    });
                }
                None => {
                    live.push(row);
                }
            }
        }
        Ok((live, reclaimed))
    }
    fn clean_reclaimed(&self, reclaimed: Vec<Reclaimed>) {
        for row in reclaimed {
            drop(row.file);
            if let Err(error) = files::remove_owner(&row.path, row.identity) {
                tracing::warn!(path=%row.path.display(),%error,"retired resource lock file remains for maintenance");
            }
        }
    }

    pub fn snapshot(&self) -> Result<PoolSnapshot> {
        self.snapshot_locked(self.catalog()?)
    }

    /// Advisory inspection for callers that already know their own claim.
    /// Check for competing rows before starting full owner validation.
    pub fn snapshot_if_competing(&self, own_id: Option<&str>) -> Result<Option<PoolSnapshot>> {
        let catalog = self.lock_catalog()?;
        let version = catalog
            .connection
            .prepare_cached(
                "SELECT version, EXISTS(SELECT 1 FROM reservations WHERE reservation_id IS NOT ?1)
                 FROM pool_schema WHERE singleton=1",
            )?
            .query_row([own_id], |row| Ok((row.get(0)?, row.get::<_, bool>(1)?)))
            .optional()?;
        require_catalog_version(version.map(|(version, _)| version))?;
        version
            .filter(|(_, competing)| *competing)
            .map(|_| self.snapshot_locked(catalog))
            .transpose()
    }

    fn snapshot_locked(&self, catalog: Catalog) -> Result<PoolSnapshot> {
        self.with_live_rows(&catalog, |_, live| PoolSnapshot::from_rows(live))
    }
}

fn require_catalog_version(version: Option<i64>) -> Result<()> {
    match version {
        Some(1) => Ok(()),
        Some(version) => bail!("unsupported resource catalog schema {version}"),
        None => bail!("resource catalog schema version is missing"),
    }
}

fn catalog_version(connection: &Connection) -> Result<Option<i64>> {
    Ok(connection
        .prepare_cached("SELECT version FROM pool_schema WHERE singleton=1")?
        .query_row([], |row| row.get(0))
        .optional()?)
}

fn open_catalog(path: &Path) -> Result<Connection> {
    let connection = Connection::open(path)?;
    connection.busy_timeout(Duration::from_secs(15))?;
    connection.execute_batch(
        "PRAGMA journal_mode=WAL; PRAGMA synchronous=FULL; PRAGMA foreign_keys=ON;",
    )?;
    let transaction = connection.begin(rusqlite::TransactionBehavior::Deferred)?;
    transaction.execute_batch("CREATE TABLE IF NOT EXISTS pool_schema(singleton INTEGER PRIMARY KEY CHECK(singleton=1), version INTEGER NOT NULL);")?;
    match catalog_version(&transaction)? {
        Some(1) => {}
        Some(version) => bail!("unsupported resource catalog schema {version}"),
        None => {
            transaction.execute("INSERT INTO pool_schema(singleton,version) VALUES(1,1)", [])?;
        }
    }
    transaction.execute_batch("CREATE TABLE IF NOT EXISTS reservations(reservation_id TEXT PRIMARY KEY, descriptor_json TEXT NOT NULL);")?;
    transaction.commit()?;
    Ok(connection)
}
