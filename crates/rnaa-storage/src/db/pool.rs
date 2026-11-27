//! Reuse idle catalog connections within a process.
//!
//! Opening a connection opens the file, reads the schema and runs the
//! connection pragmas; RNAA reads and writes the catalog thousands of times
//! per command, so it used to spend most of its catalog time opening
//! connections. An idle connection is returned here only when it is in
//! autocommit mode, so no transaction or read snapshot outlives its use.
//! Each idle connection remembers the device and inode of the catalog it was
//! opened on, so a catalog replaced at its path is never served by an old
//! connection.
//!
//! Reuse is opt-in per process ([`enable`]): the `rnaa` binary enables it and
//! closes idle connections when a command ends. Library users (tests included)
//! keep one connection per operation, because an idle WAL connection holds a
//! shared lock that blocks exclusive operations such as changing the journal
//! mode from another connection in the same process.
use super::Database;
use crate::db::Connection;
use anyhow::Result;
use rnaa_runtime::file_identity::InodeIdentity as Identity;
use std::collections::HashMap;
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::sync::{LazyLock, Mutex};

const IDLE_PER_CATALOG: usize = 8;
static ENABLED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

thread_local! {
    static ENABLED_HERE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Keep idle catalog connections for reuse in this process.
pub fn enable() {
    ENABLED.store(true, std::sync::atomic::Ordering::Release);
}

fn enabled() -> bool {
    ENABLED.load(std::sync::atomic::Ordering::Acquire) || ENABLED_HERE.with(std::cell::Cell::get)
}
const IDLE_CATALOGS: usize = 16;

#[derive(Debug, PartialEq, Eq, Hash)]
struct CatalogKey {
    path: PathBuf,
    read_only: bool,
}
type Idle = HashMap<CatalogKey, Vec<(Identity, Connection)>>;
static IDLE: LazyLock<Mutex<Idle>> = LazyLock::new(|| Mutex::new(HashMap::new()));

#[cfg(unix)]
fn identity(key: &CatalogKey) -> Option<Identity> {
    let metadata = if key.read_only {
        std::fs::symlink_metadata(&key.path)
    } else {
        std::fs::metadata(&key.path)
    }
    .ok()?;
    metadata.is_file().then(|| Identity::of(&metadata))
}

#[cfg(not(unix))]
fn identity(_key: &CatalogKey) -> Option<Identity> {
    None
}

/// A catalog connection that returns to the idle set when dropped.
#[derive(Debug)]
pub(crate) struct PooledConnection {
    connection: Option<Connection>,
    idle_key: Option<(CatalogKey, Identity)>,
}

impl PooledConnection {
    pub(super) fn detached(connection: Connection) -> Self {
        Self {
            connection: Some(connection),
            idle_key: None,
        }
    }

    pub(crate) fn take(path: &Path) -> Result<Self> {
        Self::take_with(path, Database::connect_path)
    }

    pub(crate) fn take_with(
        path: &Path,
        open: impl FnOnce(&Path) -> Result<Connection>,
    ) -> Result<Self> {
        Self::take_mode(path, false, open)
    }

    pub(super) fn take_read_only(path: &Path) -> Result<Self> {
        Self::take_mode(path, true, Database::open_read_only_path)
    }

    fn take_mode(
        path: &Path,
        read_only: bool,
        open: impl FnOnce(&Path) -> Result<Connection>,
    ) -> Result<Self> {
        let key = CatalogKey {
            path: path.into(),
            read_only,
        };
        let identity = identity(&key);
        if let Some(identity) = identity
            && let Ok(mut idle) = IDLE.lock()
            && let Some(connections) = idle.get_mut(&key)
        {
            connections.retain(|(opened, _)| *opened == identity);
            if let Some((_, connection)) = connections.pop() {
                return Ok(Self {
                    connection: Some(connection),
                    idle_key: Some((key, identity)),
                });
            }
        }
        Ok(Self {
            connection: Some(open(path)?),
            idle_key: identity.map(|identity| (key, identity)),
        })
    }
}

impl Deref for PooledConnection {
    type Target = Connection;
    fn deref(&self) -> &Connection {
        self.connection
            .as_ref()
            .expect("connection is present until drop")
    }
}

impl Drop for PooledConnection {
    fn drop(&mut self) {
        let (Some(connection), Some((key, identity))) =
            (self.connection.take(), self.idle_key.take())
        else {
            return;
        };
        if !connection.is_autocommit() || !enabled() {
            return;
        }
        let Ok(mut idle) = IDLE.lock() else {
            return;
        };
        if !idle.contains_key(&key) && idle.len() >= IDLE_CATALOGS {
            // Many short-lived projects (tests): forget the others' idle connections.
            idle.clear();
        }
        let limit = if key.read_only { 1 } else { IDLE_PER_CATALOG };
        let connections = idle.entry(key).or_default();
        if connections.len() < limit {
            connections.push((identity, connection));
        }
    }
}

/// Close every idle connection. Called when a command ends so that SQLite
/// checkpoints and removes the write-ahead log, as it did before pooling.
pub fn close_idle() {
    if let Ok(mut idle) = IDLE.lock() {
        idle.clear();
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;

    #[test]
    fn connections_are_reused_only_for_the_same_catalog_file() -> Result<()> {
        // Enable reuse for this test thread only; other tests keep the default.
        ENABLED_HERE.with(|enabled| enabled.set(true));
        let root = tempfile::tempdir()?;
        let path = root.path().join("catalog.sqlite");
        {
            let connection = PooledConnection::take(&path)?;
            connection.execute_batch("CREATE TABLE t(x INTEGER); INSERT INTO t VALUES (1);")?;
        }
        let reused = PooledConnection::take(&path)?;
        let value: i64 = reused.query_row("SELECT x FROM t", [], |row| row.get(0))?;
        assert_eq!(value, 1);
        drop(reused);
        // Replace the catalog at its path: the idle connection must not serve it.
        let other = root.path().join("other.sqlite");
        Connection::open(&other)?.execute_batch("CREATE TABLE u(y INTEGER);")?;
        std::fs::rename(&other, &path)?;
        let fresh = PooledConnection::take(&path)?;
        let tables: i64 = fresh.query_row(
            "SELECT count(*) FROM sqlite_master WHERE name='u'",
            [],
            |row| row.get(0),
        )?;
        assert_eq!(tables, 1);
        Ok(())
    }

    #[test]
    fn connections_inside_a_transaction_are_not_reused() -> Result<()> {
        ENABLED_HERE.with(|enabled| enabled.set(true));
        let root = tempfile::tempdir()?;
        let path = root.path().join("catalog.sqlite");
        {
            let connection = PooledConnection::take(&path)?;
            connection.execute_batch("CREATE TABLE t(x INTEGER); BEGIN;")?;
        }
        let connection = PooledConnection::take(&path)?;
        assert!(connection.is_autocommit());
        Ok(())
    }

    #[test]
    fn atomic_sessions_return_their_connection_even_when_the_handle_escapes() -> Result<()> {
        ENABLED_HERE.with(|enabled| enabled.set(true));
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &crate::ProjectConfig::default())?;
        db.write(|conn| {
            conn.execute_batch("CREATE TEMP TABLE marker(value); INSERT INTO marker VALUES (1)")?;
            Ok(())
        })?;
        let escaped = db.atomic(|session| {
            session.write(|conn| {
                assert_eq!(conn.execute("UPDATE marker SET value=2", [])?, 1);
                Ok(())
            })?;
            Ok(session.clone())
        })?;
        assert!(escaped.project().is_err());
        let failure: Result<()> = db.atomic(|session| {
            session.write(|conn| {
                assert_eq!(conn.execute("UPDATE marker SET value=3", [])?, 1);
                anyhow::bail!("rollback fixture")
            })
        });
        assert_eq!(failure.unwrap_err().to_string(), "rollback fixture");
        db.read(|conn| {
            assert!(conn.is_autocommit());
            assert_eq!(
                conn.query_row("SELECT value FROM marker", [], |row| row.get::<_, i64>(0))?,
                2
            );
            Ok(())
        })
    }

    #[test]
    fn cached_readers_remain_read_only_and_validate_current_project_metadata() -> Result<()> {
        ENABLED_HERE.with(|enabled| enabled.set(true));
        let root = tempfile::tempdir()?;
        let mut config = crate::ProjectConfig::default();
        let source = Database::create(root.path(), &config)?;
        let readonly = Database::open_result_source(source.path(), source.project_id(), None)?;
        let before = readonly.project()?.config_json;
        readonly.read(|conn| {
            let error = conn
                .execute("UPDATE projects SET config_json=config_json", [])
                .unwrap_err();
            assert_eq!(
                error.sqlite_error_code(),
                Some(rusqlite::ErrorCode::ReadOnly)
            );
            Ok(())
        })?;

        config.resources.cpu_threads = 3;
        source.set_project_config(&config)?;
        assert_ne!(readonly.project()?.config_json, before);
        assert!(Database::open_result_source(source.path(), "wrong-project", None).is_err());
        source.write(|conn| {
            conn.execute_batch(&format!(
                "PRAGMA user_version = {}",
                crate::db::SCHEMA_VERSION + 1
            ))
            .map_err(Into::into)
        })?;
        assert!(readonly.project().is_err());
        Ok(())
    }

    #[test]
    fn reused_resource_catalog_observes_a_changed_schema_version() -> Result<()> {
        ENABLED_HERE.with(|enabled| enabled.set(true));
        let root = tempfile::tempdir()?;
        let pool = crate::resources::ResourcePool::open(root.path())?;
        let path = pool.root().join("reservations.sqlite");
        pool.snapshot()?;
        assert_eq!(
            IDLE.lock().unwrap()[&CatalogKey {
                path: path.clone(),
                read_only: false
            }]
                .len(),
            1
        );

        let writer = Connection::open(&path)?;
        writer.execute("UPDATE pool_schema SET version=2", [])?;
        assert!(pool.snapshot().is_err());
        writer.execute("UPDATE pool_schema SET version=1", [])?;
        assert!(pool.snapshot()?.reservations.is_empty());
        Ok(())
    }
}
