//! Checked copies of the project catalog, and the way back to them.
//!
//! A filesystem that loses locks or stale pages can damage the catalog of a long
//! command. Results live in files of their own, so a copy that is some minutes old
//! loses only the record of the latest steps, and these are done again.
use super::Database;
use crate::filesystem::{sync_parent, wait_for_lock};
use crate::generations::pins::maintenance_lock_path;
use anyhow::{Context, Result, bail};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::mpsc::{RecvTimeoutError, Sender, channel},
    thread::JoinHandle,
    time::{Duration, SystemTime},
};

const KEPT: usize = 2;
const INTERVAL: Duration = Duration::from_secs(600);

fn directory(root: &Path) -> PathBuf {
    root.join(".rnaa_catalog_snapshots")
}

/// The copies of a project, the newest first.
pub fn list(root: &Path) -> Result<Vec<PathBuf>> {
    let entries = match fs::read_dir(directory(root)) {
        Ok(entries) => entries,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(Vec::new()),
        Err(error) => return Err(error.into()),
    };
    let mut copies = Vec::new();
    for entry in entries {
        let path = entry?.path();
        if path.extension().is_some_and(|name| name == "sqlite") {
            copies.push(path);
        }
    }
    // Names begin with the time.
    copies.sort_unstable_by(|a, b| b.cmp(a));
    Ok(copies)
}

/// Whether an error says that the catalog file itself is damaged.
pub fn is_damage(error: &anyhow::Error) -> bool {
    use rusqlite::ErrorCode::{DatabaseCorrupt, NotADatabase};
    let code =
        crate::error::find::<rusqlite::Error>(error).and_then(rusqlite::Error::sqlite_error_code);
    matches!(code, Some(DatabaseCorrupt | NotADatabase))
        || format!("{error:#}").contains("SQLite quick_check")
}

/// Copy the catalog unless a copy of this age exists. A damaged catalog is not copied.
fn save(db: &Database, no_older_than: Duration) -> Result<Option<PathBuf>> {
    let root = &db.root()?;
    let recent = |path: &PathBuf| {
        let changed = fs::metadata(path).and_then(|data| data.modified());
        changed.is_ok_and(|time| time.elapsed().is_ok_and(|age| age < no_older_than))
    };
    let known = list(root)?;
    if known.first().is_some_and(recent) {
        return Ok(None);
    }
    let directory = directory(root);
    fs::create_dir_all(&directory)?;
    let time = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)?
        .as_millis();
    let target = directory.join(format!("{time:014}-{}.sqlite", std::process::id()));
    let staged = target.with_extension("new");
    let copied = (|| -> Result<()> {
        // This reads every page of the tables within one transaction.
        Database::connect_path(db.path())?.execute(
            "VACUUM INTO ?1",
            [staged.to_str().context("project path is not UTF-8")?],
        )?;
        Database::inspect_catalog(&staged)?;
        fs::File::open(&staged)?.sync_all()?;
        fs::rename(&staged, &target)?;
        sync_parent(&target)
    })();
    if copied.is_err() {
        let _ = fs::remove_file(&staged);
    }
    copied?;
    for old in list(root)?.into_iter().skip(KEPT) {
        fs::remove_file(old)?;
    }
    Ok(Some(target))
}

/// Keeps copies while a long command runs, and one more at its end.
pub struct Keeper {
    stop: Option<Sender<()>>,
    thread: Option<JoinHandle<()>>,
}

impl Keeper {
    pub fn start(db: &Database) -> Self {
        let db = db.clone();
        let (stop, stopped) = channel();
        let keep = move || {
            let note = |result: Result<Option<PathBuf>>| {
                if let Err(error) = result {
                    tracing::warn!("the project catalog was not copied: {error:#}");
                }
            };
            note(save(&db, INTERVAL));
            while let Err(RecvTimeoutError::Timeout) = stopped.recv_timeout(INTERVAL) {
                note(save(&db, INTERVAL / 2));
            }
            note(save(&db, INTERVAL / 10));
        };
        let thread = std::thread::Builder::new()
            .name("rnaa-catalog-copy".into())
            .spawn(keep)
            .inspect_err(|error| tracing::warn!("the catalog is not copied: {error}"))
            .ok();
        Self {
            stop: Some(stop),
            thread,
        }
    }
}

impl Drop for Keeper {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// What a repair did.
pub struct Repaired {
    pub copy: PathBuf,
    pub age: Duration,
    /// The damaged catalog, for a look at it later.
    pub damaged: PathBuf,
}

/// Put the newest good copy in the place of a damaged catalog. Returns nothing if
/// the catalog is in order.
pub fn repair(root: &Path) -> Result<Option<Repaired>> {
    crate::catalog_home::require_unused(root)?;
    let catalog = root.join("state.sqlite");
    // A short command, or one that is just ending, holds the project for a moment.
    let exclusive = wait_for_lock(
        || maintenance_lock_path(&catalog),
        (Duration::from_secs(10), Duration::from_millis(50)),
        &crate::Fence::never(),
        || Ok(()),
    )?;
    if exclusive.is_none() {
        bail!("another rnaa command uses this project; repair it when that has ended");
    };
    let damage = match Database::inspect_catalog(&catalog) {
        Ok(_) => return Ok(None),
        Err(error) if is_damage(&error) => error,
        // Neither a missing file nor a refused read is damage.
        Err(error) => return Err(error),
    };
    let copies = list(root)?;
    let copy = copies
        .into_iter()
        .find(|copy| Database::inspect_catalog(copy).is_ok())
        .with_context(|| {
            format!("the project catalog is damaged ({damage:#}), and there is no good copy of it")
        })?;
    let age = fs::metadata(&copy)?
        .modified()?
        .elapsed()
        .unwrap_or_default();
    let restored = catalog.with_extension("sqlite.new");
    fs::copy(&copy, &restored)?;
    fs::File::open(&restored)?.sync_all()?;
    let time = crate::util::now_rfc3339().replace(':', "-");
    let beside = |suffix: &str| root.join(format!("state.sqlite{suffix}"));
    let damaged = beside(&format!(".damaged-{time}"));
    // The log goes first: with it, another database would be read wrongly.
    for suffix in ["-wal", "-shm"] {
        let log = beside(suffix);
        if log.exists() {
            fs::rename(&log, beside(&format!(".damaged-{time}{suffix}")))?;
        }
    }
    fs::rename(&catalog, &damaged)?;
    fs::rename(&restored, &catalog)?;
    sync_parent(&catalog)?;
    Ok(Some(Repaired { copy, age, damaged }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ProjectConfig;

    fn damage(root: &Path) -> Result<()> {
        use std::os::unix::fs::FileExt;
        let file = fs::File::options()
            .write(true)
            .open(root.join("state.sqlite"))?;
        // Every page but the header page.
        for page in 1..file.metadata()?.len() / 4096 {
            file.write_all_at(&[0xA5; 4096], page * 4096)?;
        }
        Ok(())
    }

    #[test]
    fn a_damaged_catalog_is_replaced_by_the_newest_good_copy() -> Result<()> {
        let folder = tempfile::tempdir()?;
        let root = folder.path();
        let db = Database::create(root, &ProjectConfig::default())?;
        db.append_event("test", None, "first", serde_json::json!({}))?;
        assert!(save(&db, INTERVAL)?.is_some());
        assert!(save(&db, INTERVAL)?.is_none(), "the copy is new enough");
        db.append_event("test", None, "second", serde_json::json!({}))?;
        std::thread::sleep(Duration::from_millis(5));
        let bad = save(&db, Duration::ZERO)?.context("no copy")?;
        fs::write(&bad, b"not a database, but the newest copy")?;
        assert!(repair(root)?.is_none(), "nothing is wrong with the catalog");

        let id = db.project_id().to_owned();
        crate::close_idle_connections();
        drop(db);
        damage(root)?;
        let repaired = repair(root)?.context("no repair")?;
        assert_ne!(repaired.copy, bad);
        assert!(repaired.damaged.exists());
        let db = Database::open(root)?;
        assert_eq!(db.project_id(), id);
        let events = db.list_events(10)?;
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].message, "first");
        Ok(())
    }

    #[test]
    fn only_the_latest_copies_are_kept_and_damage_is_never_copied() -> Result<()> {
        let folder = tempfile::tempdir()?;
        let root = folder.path();
        let db = Database::create(root, &ProjectConfig::default())?;
        for _ in 0..4 {
            std::thread::sleep(Duration::from_millis(5));
            save(&db, Duration::ZERO)?;
        }
        let kept = list(root)?;
        assert_eq!(kept.len(), KEPT);
        crate::close_idle_connections();
        damage(root)?;
        assert!(save(&db, Duration::ZERO).is_err());
        assert_eq!(list(root)?, kept);
        for copy in kept {
            fs::remove_file(copy)?;
        }
        let error = repair(root).err().context("nothing to repair from")?;
        assert!(format!("{error:#}").contains("no good copy"), "{error:#}");
        assert!(root.join("state.sqlite").exists());
        Ok(())
    }
}
