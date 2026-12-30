//! The local files of a project and their complete copies in the project.
use super::{CATALOG, owner::directory};
use crate::{
    Database,
    db::Connection,
    filesystem::{rename_replacing, sync_parent},
    manifest::digest_store,
};
use anyhow::{Context, Result};
use rnaa_runtime::file_identity::FileIdentity;
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::ErrorKind,
    path::{Path, PathBuf},
    sync::{Mutex, PoisonError},
    time::Duration,
};

/// The catalog, and the digests that save reading large files again.
const FILES: [&str; 2] = [CATALOG, digest_store::FILE_NAME];
/// The last copies in the project that came from here.
const PUBLISHED: &str = "published.json";

pub(super) struct Copies {
    root: PathBuf,
    local: PathBuf,
    id: String,
    /// A connection for each file, which knows whether others wrote to it.
    watched: Mutex<[Option<(Connection, i64)>; 2]>,
}

impl Copies {
    pub fn new(root: &Path, base: &Path) -> Result<Self> {
        let name = hex::encode(&Sha256::digest(root.as_os_str().as_encoded_bytes())[..8]);
        let local = base.join(name);
        fs::create_dir_all(&local)?;
        let path = local.join("id");
        let id = match fs::File::create_new(&path) {
            Ok(mut file) => {
                let id = uuid::Uuid::new_v4().to_string();
                std::io::Write::write_all(&mut file, id.as_bytes())?;
                id
            }
            Err(error) if error.kind() == ErrorKind::AlreadyExists => read_id(&path)?,
            Err(error) => return Err(error.into()),
        };
        Ok(Self {
            root: root.into(),
            local,
            id,
            watched: Mutex::new([None, None]),
        })
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    pub fn id(&self) -> &str {
        &self.id
    }

    pub fn local(&self, name: &str) -> PathBuf {
        self.local.join(name)
    }

    fn published(&self) -> Vec<FileIdentity> {
        let text = fs::read(self.local(PUBLISHED)).unwrap_or_default();
        serde_json::from_slice(&text).unwrap_or_default()
    }

    /// Whether nobody else wrote the catalog of the project since this computer did.
    pub fn is_current(&self) -> Result<bool> {
        let in_project = self.root.join(CATALOG);
        let identity = FileIdentity::of(&fs::metadata(&in_project)?);
        Ok(self.local(CATALOG).exists()
            && !beside(&in_project, "-wal").exists()
            && identity
                .is_some_and(|found| self.published().iter().any(|known| known.is_same_file_renamed(&found)))
            // A computer that lost its power can leave a damaged file.
            && Database::inspect_catalog(&self.local(CATALOG)).is_ok())
    }

    /// Take what the project has.
    pub fn import(&self) -> Result<()> {
        finish_retirement(&self.root)?;
        for name in FILES {
            for suffix in ["", "-wal", "-shm"] {
                remove(&beside(&self.local(name), suffix))?;
            }
        }
        for name in FILES {
            remove(&self.local(&format!("{name}.copied")))?;
        }
        remove(&self.local(PUBLISHED))?;
        copy_catalog(&self.root, &self.local)?;
        let digests = self.root.join(digest_store::FILE_NAME);
        if digests.exists() {
            // They only save time, so a damaged file is not worth an error.
            let copied = copy_database(&digests, &self.local(digest_store::FILE_NAME));
            if let Err(error) = copied {
                tracing::warn!("known digests are not used: {error:#}");
                remove(&self.local(digest_store::FILE_NAME))?;
            }
        }
        if !beside(&self.root.join(CATALOG), "-wal").exists() {
            self.note(FileIdentity::of(&fs::metadata(self.root.join(CATALOG))?))?;
        }
        Ok(())
    }

    /// Remember the copy that is in the project, or is about to be.
    fn note(&self, new: Option<FileIdentity>) -> Result<()> {
        let mut all = self.published();
        all.extend(new);
        let last = all.len().saturating_sub(2);
        let staged = self.local("published.new");
        fs::write(&staged, serde_json::to_vec(&all[last..])?)?;
        rename_replacing(&staged, &self.local(PUBLISHED))
    }

    /// Bring the project up to date with the files that changed.
    pub fn publish(&self) -> Result<()> {
        let mut watched = self.watched.lock().unwrap_or_else(PoisonError::into_inner);
        for (name, watched) in FILES.into_iter().zip(watched.iter_mut()) {
            let local = self.local(name);
            if !local.exists() {
                continue;
            }
            let (connection, copied) = match watched.take() {
                Some(known) => known,
                None => (Database::connect_path(&local)?, -1),
            };
            // This number changes when another connection writes.
            let version: i64 = connection.query_row("PRAGMA data_version", [], |row| row.get(0))?;
            let known = copied == version;
            let result = if known {
                Ok(())
            } else {
                self.publish_file(name, &connection)
            };
            *watched = Some((connection, if result.is_ok() { version } else { -1 }));
            result?;
        }
        Ok(())
    }

    fn publish_file(&self, name: &str, connection: &Connection) -> Result<()> {
        let staged = self.local("copy.new");
        remove(&staged)?;
        // This reads every page of the tables within one transaction.
        connection.execute(
            "VACUUM INTO ?1",
            [staged.to_str().context("path is not UTF-8")?],
        )?;
        let target = self.root.join(name);
        let next = waiting(&target);
        // A command that changed nothing has nothing to copy.
        let digest = digest_of(&staged)?;
        let copied = self.local(&format!("{name}.copied"));
        let same =
            target.exists() && fs::read_to_string(&copied).is_ok_and(|known| known == digest);
        if same {
            return remove(&staged);
        }
        fs::copy(&staged, &next)?;
        remove(&staged)?;
        remove(&copied)?;
        let file = fs::File::options().write(true).open(&next)?;
        file.sync_all()?;
        if name == CATALOG {
            self.note(FileIdentity::of(&file.metadata()?))?;
        }
        // Some filesystems do not rename an open file.
        drop(file);
        if !super::Owner::is(self)? {
            remove(&next)?;
            anyhow::bail!("another computer took the project over");
        }
        put_in_place(&target)?;
        Ok(fs::write(copied, digest)?)
    }
}

fn digest_of(path: &Path) -> Result<String> {
    let mut hash = crate::util::HashingWriter::new(std::io::sink());
    std::io::copy(&mut fs::File::open(path)?, &mut hash)?;
    Ok(hash.finish().1.sha256)
}

/// Where a new copy waits in the project, and the log of the old one.
fn waiting(target: &Path) -> PathBuf {
    let project = target.parent().unwrap_or(Path::new("."));
    let name = target.file_name().unwrap_or_default();
    beside(&directory(project).join(name), ".next")
}

fn retired_log(target: &Path) -> PathBuf {
    waiting(target).with_extension("wal.old")
}

fn read_id(path: &Path) -> Result<String> {
    // Another command may be writing it.
    for _ in 0..50 {
        let id = fs::read_to_string(path)?;
        if !id.is_empty() {
            return Ok(id);
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    let id = uuid::Uuid::new_v4().to_string();
    fs::write(path, &id)?;
    Ok(id)
}

pub(super) fn beside(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

fn remove(path: &Path) -> Result<()> {
    match fs::remove_file(path) {
        Err(error) if error.kind() != ErrorKind::NotFound => {
            Err(error).with_context(|| format!("cannot remove {}", path.display()))
        }
        _ => Ok(()),
    }
}

/// Rename the new copy over the old one. A write-ahead log from a version that worked in
/// the project itself belongs to the old one, and would spoil the new one. It is out of
/// the way first; whoever finds only that step done does the other.
fn put_in_place(target: &Path) -> Result<()> {
    let log = beside(target, "-wal");
    if log.exists() {
        rename_replacing(&log, &retired_log(target))?;
    }
    remove(&beside(target, "-shm"))?;
    rename_replacing(&waiting(target), target)?;
    sync_parent(target)?;
    remove(&retired_log(target))
}

fn finish_retirement(root: &Path) -> Result<()> {
    let target = root.join(CATALOG);
    let next = waiting(&target);
    if retired_log(&target).exists() && next.exists() && Database::inspect_catalog(&next).is_ok() {
        put_in_place(&target)?;
    }
    Ok(())
}

/// Copy a database with its log, and make one complete file of them.
fn copy_database(source: &Path, target: &Path) -> Result<()> {
    fs::copy(source, target)?;
    let log = beside(source, "-wal");
    if log.exists() {
        fs::copy(&log, beside(target, "-wal"))?;
    }
    let copied = Database::connect_path(target)?;
    copied.query_row("PRAGMA wal_checkpoint(TRUNCATE)", [], |_| Ok(()))?;
    Ok(())
}

/// Copy the catalog of a project to a directory. Returns how old it is.
pub(super) fn copy_catalog(root: &Path, directory: &Path) -> Result<Duration> {
    let source = root.join(CATALOG);
    let target = directory.join(CATALOG);
    let mut attempts = 0..3;
    loop {
        // Someone may replace the file, or an older version may write to it meanwhile.
        let copied = copy_database(&source, &target)
            .and_then(|()| Database::inspect_catalog(&target).map(drop));
        match copied {
            Ok(()) => break,
            Err(error) if attempts.next().is_none() => {
                return Err(error).with_context(|| format!("cannot copy {}", source.display()));
            }
            Err(_) => std::thread::sleep(Duration::from_millis(300)),
        }
        for suffix in ["", "-wal", "-shm"] {
            remove(&beside(&target, suffix))?;
        }
    }
    let written = fs::metadata(&source)?.modified()?;
    Ok(written.elapsed().unwrap_or_default())
}
