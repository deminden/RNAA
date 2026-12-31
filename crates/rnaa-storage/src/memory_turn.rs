//! Which run is to blame when the memory of a command is used up.
//!
//! The limit is that of the whole process, and the run that is mapped at that moment may be
//! small. So it steps aside, the command ends after the runs in work, and a fresh command
//! counts it first and alone. Only a run that does not fit there needs a larger machine.
use crate::{
    error::{self, Condition},
    paths::ProjectPaths,
    resources::ExecutionResources,
};
use anyhow::Result;
use std::{
    collections::HashMap,
    fs,
    path::{Path, PathBuf},
    sync::{LazyLock, Mutex, MutexGuard, PoisonError},
};

#[derive(Default)]
struct Turn {
    /// Counted alone, as it stepped aside in an earlier command.
    alone: Option<String>,
    aside: Vec<String>,
}

static TURNS: LazyLock<Mutex<HashMap<PathBuf, Turn>>> = LazyLock::new(Mutex::default);

fn turns() -> MutexGuard<'static, HashMap<PathBuf, Turn>> {
    TURNS.lock().unwrap_or_else(PoisonError::into_inner)
}

fn key(root: &Path) -> PathBuf {
    root.canonicalize().unwrap_or_else(|_| root.into())
}

fn file(paths: &ProjectPaths) -> PathBuf {
    paths.logs_dir.join("count-first.txt")
}

/// Begin a command that counts, and get the run that it counts first and alone.
pub fn begin(paths: &ProjectPaths) -> Option<String> {
    let path = file(paths);
    let alone = fs::read_to_string(&path)
        .ok()
        .map(|run| run.trim().to_owned())
        .filter(|run| !run.is_empty());
    let _ = fs::remove_file(path);
    let turn = Turn {
        alone: alone.clone(),
        aside: Vec::new(),
    };
    turns().insert(key(&paths.root), turn);
    alone
}

/// The other runs may be counted from now on.
pub fn all_together(root: &Path) {
    if let Some(turn) = turns().get_mut(&key(root)) {
        turn.alone = None;
    }
}

/// Ask a run to step aside. It is refused if the run was alone in a fresh process, as then
/// it is the run that needs the memory.
pub fn step_aside(root: &Path, run: &str) -> bool {
    let mut turns = turns();
    let turn = turns.entry(key(root)).or_default();
    if turn.alone.as_deref() == Some(run) {
        return false;
    }
    if !turn.aside.iter().any(|other| other == run) {
        turn.aside.push(run.into());
    }
    true
}

/// The error for a run that finds the memory of this process used up. `used` says how far.
pub fn refuse(resources: &ExecutionResources, used: impl std::fmt::Display) -> anyhow::Error {
    let (root, run) = resources.run();
    let refused = |message| Condition::ResourceRefused.with_message(message);
    if run.is_some_and(|run| step_aside(root, run)) {
        return error::needs(
            refused(format_args!(
                "{used}, maybe for other runs; this run is repeated alone in a fresh process"
            )),
            error::Need::Turn,
        );
    }
    error::needs(
        refused(format_args!(
            "quantification reached its memory limit: {used}, and it counted only this run; raise the limit"
        )),
        error::Need::Resource("memory"),
    )
}

pub fn stepped_aside(root: &Path, run: &str) -> bool {
    let turns = turns();
    let turn = turns.get(&key(root));
    turn.is_some_and(|turn| turn.aside.iter().any(|other| other == run))
}

/// Whether this command begins nothing more.
pub fn is_over(root: &Path) -> bool {
    let turns = turns();
    turns
        .get(&key(root))
        .is_some_and(|turn| !turn.aside.is_empty())
}

/// End the command, and tell the next one which run to count first.
pub fn end(paths: &ProjectPaths) -> Result<FreshCommandNeeded> {
    let turn = turns().remove(&key(&paths.root)).unwrap_or_default();
    let run = turn.aside.into_iter().next().unwrap_or_default();
    fs::create_dir_all(&paths.logs_dir)?;
    fs::write(file(paths), &run)?;
    Ok(FreshCommandNeeded { run })
}

/// The command ended early, and the next one goes on where it stopped.
#[derive(Debug)]
pub struct FreshCommandNeeded {
    pub run: String,
}

impl std::fmt::Display for FreshCommandNeeded {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "the memory of this command is used up, maybe by earlier runs; a fresh one counts {} first",
            self.run
        )
    }
}

impl std::error::Error for FreshCommandNeeded {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_run_steps_aside_once_and_is_judged_when_it_is_alone() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        assert_eq!(begin(&paths), None);
        assert!(!is_over(root.path()));
        assert!(step_aside(root.path(), "RUN2"));
        assert!(step_aside(root.path(), "RUN1"));
        assert!(is_over(root.path()));
        assert!(stepped_aside(root.path(), "RUN1"));
        assert!(!stepped_aside(root.path(), "RUN3"));
        assert_eq!(end(&paths)?.run, "RUN2");

        assert_eq!(begin(&paths).as_deref(), Some("RUN2"));
        assert!(!step_aside(root.path(), "RUN2"), "it is alone now");
        assert!(!is_over(root.path()));
        all_together(root.path());
        assert!(step_aside(root.path(), "RUN2"));
        // A command that was killed leaves nothing behind.
        assert_eq!(begin(&paths), None);
        assert!(!is_over(root.path()));
        Ok(())
    }
}
