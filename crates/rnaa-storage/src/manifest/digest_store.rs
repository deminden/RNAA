//! Digests of large files, kept between commands of one project.
//!
//! Every command used to hash each registered FASTQ again before trusting it,
//! so an analysis read the whole raw cohort. Entries follow the rules of the
//! process cache: one counts only while the file keeps the exact identity it
//! had when its bytes were read. The store is a cache. Any failure to read or
//! write it falls back to hashing, and it can be deleted at any time.
use super::digest_cache::{Algorithm, FileIdentity};
use crate::db::Connection;
use anyhow::Result;
use rusqlite::{OptionalExtension, params};
use std::{
    path::Path,
    sync::{Mutex, MutexGuard, PoisonError},
    time::Duration,
};

pub const FILE_NAME: &str = "digests.sqlite";
/// Smaller files hash faster than they are worth recording.
const MINIMUM_BYTES: u64 = 1024 * 1024;

static STORE: Mutex<Option<Connection>> = Mutex::new(None);

fn store() -> MutexGuard<'static, Option<Connection>> {
    STORE.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Keep this process's digests of large files beside the catalog of the project.
pub fn attach(db: &crate::Database) {
    match open(&db.path().with_file_name(FILE_NAME)) {
        Ok(connection) => *store() = Some(connection),
        Err(error) => tracing::debug!(%error, "file digests are not kept between commands"),
    }
}

/// Close the store, so that its journal is folded into the main file.
pub fn detach() {
    store().take();
}

fn open(path: &Path) -> Result<Connection> {
    let connection = Connection::open(path)?;
    connection.busy_timeout(Duration::from_secs(1))?;
    connection.execute_batch(
        "PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL;
         CREATE TABLE IF NOT EXISTS digests(path TEXT NOT NULL, algorithm TEXT NOT NULL,
             identity TEXT NOT NULL, digest TEXT NOT NULL,
             PRIMARY KEY(path, algorithm)) WITHOUT ROWID;",
    )?;
    Ok(connection)
}

fn algorithm_name(algorithm: Algorithm) -> &'static str {
    match algorithm {
        Algorithm::Sha256 => "sha256",
        Algorithm::Md5 => "md5",
    }
}

pub(super) fn lookup(path: &Path, algorithm: Algorithm, identity: FileIdentity) -> Option<String> {
    if identity.len() < MINIMUM_BYTES {
        return None;
    }
    find(store().as_ref()?, path, algorithm, identity).ok()?
}

fn find(
    connection: &Connection,
    path: &Path,
    algorithm: Algorithm,
    identity: FileIdentity,
) -> Result<Option<String>> {
    let Some(path) = path.to_str() else {
        return Ok(None);
    };
    let known: Option<(String, String)> = connection
        .prepare_cached("SELECT identity, digest FROM digests WHERE path=?1 AND algorithm=?2")?
        .query_row(params![path, algorithm_name(algorithm)], |row| {
            Ok((row.get(0)?, row.get(1)?))
        })
        .optional()?;
    // The command may run on another computer than the one that read the file.
    Ok(known
        .filter(|(known, _)| {
            serde_json::from_str::<FileIdentity>(known)
                .is_ok_and(|known| known.is_same_file(&identity))
        })
        .map(|(_, digest)| digest))
}

pub(super) fn remember(path: &Path, algorithm: Algorithm, identity: FileIdentity, digest: &str) {
    if identity.len() < MINIMUM_BYTES {
        return;
    }
    if let Some(connection) = store().as_ref()
        && let Err(error) = save(connection, path, algorithm, identity, digest)
    {
        tracing::debug!(path = %path.display(), %error, "file digest was not kept");
    }
}

fn save(
    connection: &Connection,
    path: &Path,
    algorithm: Algorithm,
    identity: FileIdentity,
    digest: &str,
) -> Result<()> {
    if let Some(path) = path.to_str() {
        connection.execute_cached(
            "INSERT INTO digests(path, algorithm, identity, digest) VALUES(?1, ?2, ?3, ?4)
             ON CONFLICT(path, algorithm) DO UPDATE
             SET identity=excluded.identity, digest=excluded.digest",
            params![
                path,
                algorithm_name(algorithm),
                serde_json::to_string(&identity)?,
                digest
            ],
        )?;
    }
    Ok(())
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn a_digest_survives_reopening_only_for_the_unchanged_file() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq.gz");
        fs::write(&path, vec![1; 2048])?;
        let identity = || -> Result<_> { Ok(FileIdentity::of(&fs::metadata(&path)?).unwrap()) };
        let original = identity()?;
        let store = root.path().join(FILE_NAME);
        save(&open(&store)?, &path, Algorithm::Sha256, original, "first")?;

        let reopened = open(&store)?;
        let get = |algorithm, identity| find(&reopened, &path, algorithm, identity);
        assert_eq!(get(Algorithm::Sha256, original)?.as_deref(), Some("first"));
        assert_eq!(get(Algorithm::Md5, original)?, None);

        // Same length and restored modification time, but the inode changed.
        let modified = fs::metadata(&path)?.modified()?;
        std::thread::sleep(Duration::from_millis(20));
        fs::write(&path, vec![2; 2048])?;
        fs::File::options()
            .write(true)
            .open(&path)?
            .set_modified(modified)?;
        let rewritten = identity()?;
        assert_ne!(rewritten, original);
        assert_eq!(get(Algorithm::Sha256, rewritten)?, None);
        save(&reopened, &path, Algorithm::Sha256, rewritten, "second")?;
        assert_eq!(get(Algorithm::Sha256, original)?, None);
        assert_eq!(
            get(Algorithm::Sha256, rewritten)?.as_deref(),
            Some("second")
        );
        Ok(())
    }

    #[test]
    fn an_unreadable_store_is_not_an_error() -> Result<()> {
        let root = tempfile::tempdir()?;
        let store = root.path().join(FILE_NAME);
        fs::write(&store, "not a database, and long enough to have a header")?;
        assert!(open(&store).is_err());
        Ok(())
    }
}
