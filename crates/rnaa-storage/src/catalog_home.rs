//! A place on local disk for the catalog of a project on a network filesystem.
//!
//! SQLite needs shared memory and locks that a network filesystem does not give to
//! several computers. So the project keeps only complete copies of its catalog there,
//! each put in place by renaming it, and commands work on a local file.
//!
//! - One computer at a time works on a project. It holds the project with files that
//!   need no locks, see [`owner`], and all commands on it share the local file.
//! - The copy in the project follows within half a minute, and at the end of a command.
//! - Commands on other computers that only read use the copy in the project. Those that
//!   write wait until the project is free, or say who has it.
mod copies;
mod owner;
#[cfg(test)]
mod tests;

use crate::{
    config::ProjectConfig,
    error::Condition,
    filesystem::{self, LockMode, lock_options, try_file_lock},
    signals,
};
use anyhow::{Context, Result, bail};
use copies::Copies;
use owner::{Owner, Seen};
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
    sync::{
        Arc, Mutex, PoisonError,
        mpsc::{Receiver, RecvTimeoutError, Sender, channel},
    },
    thread::JoinHandle,
    time::{Duration, Instant},
};

pub(crate) const CATALOG: &str = "state.sqlite";
/// `storage.catalog_dir` for a catalog in the project, whatever its filesystem.
pub const IN_PROJECT: &str = "project";

/// How a command uses the project.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Use {
    Read,
    Write,
}

/// The projects of this process whose catalog is somewhere else.
static MOVED: Mutex<Vec<(PathBuf, PathBuf)>> = Mutex::new(Vec::new());

fn moved<T>(find: impl FnOnce(&mut Vec<(PathBuf, PathBuf)>) -> T) -> T {
    find(&mut MOVED.lock().unwrap_or_else(PoisonError::into_inner))
}

/// The catalog that this process opens for the project at `root`.
pub(crate) fn catalog_path(root: &Path) -> PathBuf {
    let elsewhere = moved(|all| {
        // Most projects have their catalog, and then no path is looked up.
        let known = (!all.is_empty()).then(|| fs::canonicalize(root).ok())??;
        let (_, path) = all.iter().find(|(root, _)| *root == known)?;
        Some(path.clone())
    });
    elsewhere.unwrap_or_else(|| root.join(CATALOG))
}

/// The project of a catalog that is somewhere else.
pub(crate) fn root_of(catalog: &Path) -> Option<PathBuf> {
    moved(|all| Some(all.iter().find(|(_, path)| path == catalog)?.0.clone()))
}

/// Where to look what another project, or this one, owns at this moment.
pub(crate) fn latest_catalog(recorded: &Path) -> Result<PathBuf> {
    let root = recorded.parent().context("a catalog has no directory")?;
    let path = catalog_path(root);
    if path == root.join(CATALOG) {
        require_unused(root)?;
        return Ok(recorded.into());
    }
    Ok(path)
}

/// While this exists, commands of this process find the catalog in its place.
struct Moved(PathBuf);

impl Moved {
    fn new(root: &Path, catalog: PathBuf) -> Self {
        moved(|all| all.push((root.into(), catalog.clone())));
        Self(catalog)
    }
}

impl Drop for Moved {
    fn drop(&mut self) {
        moved(|all| all.retain(|(_, path)| *path != self.0));
    }
}

/// What a command that only reads knows about the catalog it shows.
#[derive(Clone, Debug, serde::Serialize)]
pub struct Shown {
    /// Seconds since the copy in the project was written.
    pub age_seconds: u64,
    /// The computer and command that use the project now.
    pub in_use_by: Option<String>,
}

/// The catalog of a project for the time of one command.
pub struct Home {
    kind: Kind,
}

enum Kind {
    InProject,
    /// A private copy. Nothing that is written to it reaches the project.
    Copy {
        shown: Shown,
        _moved: Moved,
        _directory: tempfile::TempDir,
    },
    Shared(Option<Shared>),
}

/// The local directory that all commands on this computer share.
struct Shared {
    copies: Arc<Copies>,
    stop: Option<Sender<()>>,
    publisher: Option<JoinHandle<()>>,
    users: Arc<File>,
    _moved: Moved,
}

impl Home {
    /// What is known if this command sees a copy of the catalog.
    pub fn shown(&self) -> Option<&Shown> {
        match &self.kind {
            Kind::Copy { shown, .. } => Some(shown),
            _ => None,
        }
    }

    pub fn is_local(&self) -> bool {
        matches!(self.kind, Kind::Shared(_))
    }

    /// Find the catalog of `root`, and copy it to local disk if that is its place.
    /// While another command has the project, try for the time of `wait`.
    pub fn enter(
        root: &Path,
        config: &ProjectConfig,
        command: &str,
        use_: Use,
        wait: Option<Duration>,
    ) -> Result<Self> {
        let started = Instant::now();
        let mut told = false;
        loop {
            let left = wait.map(|wait| wait.saturating_sub(started.elapsed()));
            let patience = owner::Patience {
                longest: left.unwrap_or(Duration::MAX),
                ..Default::default()
            };
            let error = match Self::enter_with(root, config, command, use_, patience) {
                Err(error) if crate::error::find::<owner::InUse>(&error).is_some() => error,
                entered => return entered,
            };
            let Some(left) = left.filter(|left| !left.is_zero()) else {
                return Err(error);
            };
            if !std::mem::replace(&mut told, true) {
                eprintln!(
                    "waiting: {error:#}. Gives up in {} s",
                    left.as_secs().max(1)
                );
            }
            std::thread::sleep(left.min(Duration::from_secs(1)));
        }
    }

    fn enter_with(
        root: &Path,
        config: &ProjectConfig,
        command: &str,
        use_: Use,
        patience: owner::Patience,
    ) -> Result<Self> {
        let in_project = Self {
            kind: Kind::InProject,
        };
        if !root.join(CATALOG).exists() {
            return Ok(in_project);
        }
        let Some(base) = base(root, &config.storage.catalog_dir)? else {
            return Ok(in_project);
        };
        let root = fs::canonicalize(root)?;
        let copies = Arc::new(Copies::new(&root, &base)?);
        let mut users = lock_options(true).open(copies.local("users.lock"))?;
        let started = Instant::now();
        loop {
            // Alone, this command looks after the local file. Others use it as it is.
            let alone = try_file_lock(&users, LockMode::Exclusive)?;
            if alone && !Self::take(&copies, command, use_, patience)? {
                return Self::copy(&root, &base);
            }
            // The lock file keeps the lock of the first command until all have ended.
            if alone {
                users.unlock()?;
            }
            if try_file_lock(&users, LockMode::Shared)? && Owner::is(&copies)? {
                break;
            }
            // One that starts or ends beside this takes seconds. One that hangs, or lost the
            // project to another computer, would keep the others waiting for ever.
            if started.elapsed() >= patience.beside.min(patience.longest) {
                return Err(owner::InUse::error(
                    "another rnaa command on this computer uses this project and neither gives it back nor shares it. `ps` lists it; end it, or try again".into(),
                ));
            }
            users = lock_options(true).open(copies.local("users.lock"))?;
            std::thread::sleep(Duration::from_millis(50));
        }
        let moved = Moved::new(&root, copies.local(CATALOG));
        let (stop, stopped) = channel();
        let users = Arc::new(users);
        let publisher = {
            let (copies, users) = (Arc::clone(&copies), Arc::clone(&users));
            let command = command.to_owned();
            signals::note_termination();
            signals::end_in_time();
            std::thread::Builder::new()
                .name("rnaa-catalog-home".into())
                .spawn(move || publish_until(&copies, &users, &command, &stopped))?
        };
        Ok(Self {
            kind: Kind::Shared(Some(Shared {
                copies,
                stop: Some(stop),
                publisher: Some(publisher),
                users,
                _moved: moved,
            })),
        })
    }

    /// Get the project and a current local file. Returns false for a command that only
    /// reads if another computer has the project.
    fn take(copies: &Copies, command: &str, use_: Use, patience: owner::Patience) -> Result<bool> {
        match Owner::look(copies)? {
            Seen::Ours => {}
            Seen::Free => Owner::claim(copies, command)?,
            Seen::Taken(other) if use_ == Use::Read && !other.is_dead_here() => return Ok(false),
            Seen::Taken(other) => other.wait_until_free(copies, command, patience)?,
        }
        // After a kill, the local file has more than the project.
        if !copies.is_current()? {
            copies.import()?;
        }
        Ok(true)
    }

    /// Let a command that only reads look at the last copy in the project.
    fn copy(root: &Path, base: &Path) -> Result<Self> {
        let directory = tempfile::Builder::new().prefix("copy-").tempdir_in(base)?;
        let age = copies::copy_catalog(root, directory.path())?;
        let in_use_by = Owner::describe(root)?;
        Ok(Self {
            kind: Kind::Copy {
                shown: Shown {
                    age_seconds: age.as_secs(),
                    in_use_by,
                },
                _moved: Moved::new(root, directory.path().join(CATALOG)),
                _directory: directory,
            },
        })
    }

    /// Write the last state to the project and give it back. This is the end of a command.
    pub fn leave(mut self) -> Result<()> {
        match &mut self.kind {
            Kind::Shared(shared) => shared.take().map_or(Ok(()), Shared::leave),
            _ => Ok(()),
        }
    }
}

impl Drop for Home {
    fn drop(&mut self) {
        if let Kind::Shared(shared) = &mut self.kind
            && let Some(shared) = shared.take()
            && let Err(error) = shared.leave()
        {
            eprintln!("warning: the project has no copy of the latest catalog: {error:#}");
        }
    }
}

impl Shared {
    fn leave(mut self) -> Result<()> {
        drop(self.stop.take());
        if let Some(publisher) = self.publisher.take() {
            let _ = publisher.join();
        }
        give_back(&self.copies, &self.users)
    }
}

/// Another command on this computer goes on with the project, and does this at its end.
fn give_back(copies: &Copies, users: &File) -> Result<()> {
    users.unlock()?;
    if try_file_lock(users, LockMode::Exclusive)? && Owner::is(copies)? {
        copies.publish()?;
        Owner::release(copies)?;
    }
    Ok(())
}

/// How often an owner says that it lives.
const SIGN: Duration = Duration::from_secs(10);
/// How often the project gets a copy. One that takes long is made less often.
const COPY: Duration = Duration::from_secs(30);

fn publish_until(copies: &Copies, users: &File, command: &str, stopped: &Receiver<()>) {
    // One of the commands on this computer does this for all.
    let Ok(lock) = lock_options(true).open(copies.local("publisher.lock")) else {
        return;
    };
    let mut publisher = false;
    let mut signed: Option<Instant> = None;
    let mut next_copy = Instant::now() + COPY;
    let mut warned = false;
    loop {
        if signals::termination_requested() {
            // The rest of the process may be busy for long, and is about to be killed.
            if let Err(error) = give_back(copies, users) {
                eprintln!("warning: the project has no copy of the latest catalog: {error:#}");
            }
            signals::end_by_signal();
        }
        publisher = publisher || try_file_lock(&lock, LockMode::Exclusive).unwrap_or(false);
        if publisher && signed.is_none_or(|time| time.elapsed() >= SIGN) {
            signed = Some(Instant::now());
            match Owner::sign(copies, command) {
                Ok(true) => {}
                Ok(false) => {
                    // What this computer still did is not in the catalog of the new owner.
                    eprintln!(
                        "error: this computer did not reach {} for minutes, and another one took the project over. Start the command again to go on",
                        copies.root().display()
                    );
                    std::process::exit(1);
                }
                Err(error) => tracing::warn!("no sign of life in the project: {error:#}"),
            }
        }
        if publisher && Instant::now() >= next_copy {
            let started = Instant::now();
            match copies.publish() {
                Ok(()) => warned = false,
                Err(error) => {
                    tracing::warn!("the project catalog was not copied: {error:#}");
                    if !std::mem::replace(&mut warned, true) {
                        eprintln!(
                            "warning: the catalog could not be copied to the project and is only in {} until that works: {error:#}",
                            copies.local(CATALOG).display()
                        );
                    }
                }
            }
            next_copy = Instant::now() + COPY.max(started.elapsed() * 20);
        }
        match stopped.recv_timeout(Duration::from_millis(250)) {
            Err(RecvTimeoutError::Timeout) => {}
            _ => return,
        }
    }
}

/// The directory for local catalogs, or nothing if this project keeps its own.
fn base(root: &Path, setting: &str) -> Result<Option<PathBuf>> {
    let chosen = match setting {
        IN_PROJECT => return Ok(None),
        "" => {
            if !filesystem::on_network(root) {
                return Ok(None);
            }
            // The same place for every command, also if a batch job has its own TMPDIR.
            let usual = cfg!(target_os = "linux").then(|| PathBuf::from("/tmp"));
            let found = usual
                .into_iter()
                .chain([std::env::temp_dir()])
                .find(|path| path.is_dir() && !filesystem::on_network(path));
            let Some(found) = found else {
                eprintln!(
                    "warning: no local directory was found for catalogs, which are not safe on a network filesystem. Name one with storage.catalog_dir in rnaa.toml"
                );
                return Ok(None);
            };
            found
        }
        path => {
            let path = PathBuf::from(path);
            if filesystem::on_network(&path) {
                return Err(Condition::InvalidConfiguration.with_message(format_args!(
                    "storage.catalog_dir {} is on a network filesystem; choose a directory on local disk",
                    path.display()
                )));
            }
            path
        }
    };
    Ok(Some(own_directory(&chosen)?))
}

/// A directory on local disk to use instead of one on a network filesystem.
pub(crate) fn local_base(wanted: &Path) -> Result<Option<PathBuf>> {
    base(wanted, "")
}

/// Everyone can write to /tmp, so the directory must belong to this user.
fn own_directory(parent: &Path) -> Result<PathBuf> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::{DirBuilderExt, MetadataExt};
        // SAFETY: geteuid has no preconditions.
        let user = unsafe { libc::geteuid() };
        let path = parent.join(format!("rnaa-catalog-{user}"));
        fs::DirBuilder::new()
            .recursive(true)
            .mode(0o700)
            .create(&path)
            .with_context(|| format!("cannot create {} for the catalog", path.display()))?;
        let found = path.symlink_metadata()?;
        if !found.is_dir() || found.uid() != user {
            bail!(
                "{} belongs to someone else; name another place with storage.catalog_dir",
                path.display()
            );
        }
        Ok(path.canonicalize()?)
    }
    #[cfg(not(unix))]
    {
        let path = parent.join("rnaa-catalog");
        fs::create_dir_all(&path)?;
        Ok(path)
    }
}

/// A warning about a project that keeps its catalog on a network filesystem.
pub fn warning(root: &Path, config: &ProjectConfig) -> Option<String> {
    if config.storage.catalog_dir != IN_PROJECT {
        return None;
    }
    filesystem::network_warning(root)
}

/// Refuse to touch the catalog in the project while a command uses it.
pub(crate) fn require_unused(root: &Path) -> Result<()> {
    if let Some(user) = Owner::describe(root)? {
        bail!(
            "{} is in use {user}; try again when that has ended",
            root.display()
        );
    }
    Ok(())
}
