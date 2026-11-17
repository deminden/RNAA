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
use anyhow::Result;
use rusqlite::Connection;
use std::collections::HashMap;
use std::ops::{Deref, DerefMut};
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

type Identity = (u64, u64);
type Idle = HashMap<PathBuf, Vec<(Identity, Connection)>>;
static IDLE: LazyLock<Mutex<Idle>> = LazyLock::new(|| Mutex::new(HashMap::new()));

#[cfg(unix)]
fn identity(path: &Path) -> Option<Identity> {
    use std::os::unix::fs::MetadataExt;
    let metadata = std::fs::metadata(path).ok()?;
    metadata.is_file().then(|| (metadata.dev(), metadata.ino()))
}

#[cfg(not(unix))]
fn identity(_path: &Path) -> Option<Identity> {
    None
}

/// A catalog connection that returns to the idle set when dropped.
pub(crate) struct PooledConnection {
    connection: Option<Connection>,
    path: PathBuf,
    identity: Option<Identity>,
}

impl PooledConnection {
    pub(crate) fn take(path: &Path) -> Result<Self> {
        let identity = identity(path);
        if let Some(identity) = identity
            && let Ok(mut idle) = IDLE.lock()
            && let Some(connections) = idle.get_mut(path)
        {
            connections.retain(|(opened, _)| *opened == identity);
            if let Some((_, connection)) = connections.pop() {
                return Ok(Self {
                    connection: Some(connection),
                    path: path.to_path_buf(),
                    identity: Some(identity),
                });
            }
        }
        Ok(Self {
            connection: Some(Database::connect_path(path)?),
            path: path.to_path_buf(),
            identity,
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

impl DerefMut for PooledConnection {
    fn deref_mut(&mut self) -> &mut Connection {
        self.connection
            .as_mut()
            .expect("connection is present until drop")
    }
}

impl Drop for PooledConnection {
    fn drop(&mut self) {
        let (Some(connection), Some(identity)) = (self.connection.take(), self.identity) else {
            return;
        };
        if !connection.is_autocommit() || !enabled() {
            return;
        }
        let Ok(mut idle) = IDLE.lock() else {
            return;
        };
        if !idle.contains_key(&self.path) && idle.len() >= IDLE_CATALOGS {
            // Many short-lived projects (tests): forget the others' idle connections.
            idle.clear();
        }
        let connections = idle.entry(self.path.clone()).or_default();
        if connections.len() < IDLE_PER_CATALOG {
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
}
