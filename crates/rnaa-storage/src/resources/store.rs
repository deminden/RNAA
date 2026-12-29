use super::{AdmissionWait, OwnerFileIdentity, PoolSnapshot, ReservationSnapshot, files, platform};
use crate::db::{Connection, PooledConnection};
use crate::error::{Condition, condition};
use anyhow::{Context, Result, bail};
use rusqlite::OptionalExtension;
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
    sync::{Arc, Condvar, Mutex, PoisonError},
    time::Duration,
};

/// Threads of this process that share a catalog wait here and wake in turn.
/// The file lock behind it still excludes other processes, but it can only be
/// polled, and sleeping workers would leave the catalog idle between turns.
static BUSY_CATALOGS: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());
static CATALOG_FREED: Condvar = Condvar::new();
const CATALOG_TIMEOUT: Duration = Duration::from_secs(15);

struct CatalogTurn(PathBuf);

impl CatalogTurn {
    fn wait(root: &Path) -> Result<Self> {
        let busy = BUSY_CATALOGS.lock().unwrap_or_else(PoisonError::into_inner);
        let (mut busy, waited) = CATALOG_FREED
            .wait_timeout_while(busy, CATALOG_TIMEOUT, |busy| {
                busy.iter().any(|held| held == root)
            })
            .unwrap_or_else(PoisonError::into_inner);
        if waited.timed_out() {
            bail!("resource catalog is busy; retry");
        }
        busy.push(root.to_owned());
        Ok(Self(root.to_owned()))
    }
}

impl Drop for CatalogTurn {
    fn drop(&mut self) {
        let mut busy = BUSY_CATALOGS.lock().unwrap_or_else(PoisonError::into_inner);
        busy.retain(|held| *held != self.0);
        drop(busy);
        CATALOG_FREED.notify_all();
    }
}

#[derive(Clone)]
pub struct ResourcePool {
    pub(super) root: PathBuf,
    pub(super) memory_pressure: Option<Arc<dyn Fn() -> Result<bool> + Send + Sync>>,
    /// Whether a scheduler divides the CPUs among the tasks of this command.
    pub(super) scheduled: bool,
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
    // Fields drop in order: release the file lock before the next thread's turn.
    _guard: File,
    _turn: CatalogTurn,
}
struct Reclaimed {
    path: PathBuf,
    // Absent for a claim from an earlier boot whose lock file was lost.
    file: Option<File>,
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
            scheduled: false,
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
        let turn = CatalogTurn::wait(&self.root)?;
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
            _turn: turn,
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
            let owner = match files::try_owner(&path, row.owner_file_identity) {
                Ok(Some(file)) => Some(Some(file)),
                Ok(None) => None,
                // Claims are not flushed to disk, so a power loss can separate
                // a record from its lock file. The restart ended its owner.
                Err(error)
                    if row.predates(platform::boot_session())
                        && condition(&error) == Some(Condition::InputChanged) =>
                {
                    Some(None)
                }
                Err(error) => {
                    return Err(error.context(format!(
                        "cannot establish ownership of resource reservation {id}; its record is held"
                    )));
                }
            };
            match owner {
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
            // Leave a file that is not the recorded one for explicit recovery.
            if row.file.is_none() {
                continue;
            }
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
    // Reservations mean nothing after the host stops, so commits do not wait
    // for the disk. NORMAL keeps the WAL catalog consistent through a power
    // loss and can only lose its latest commits.
    connection.execute_batch(
        "PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL; PRAGMA foreign_keys=ON;",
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
