//! Two directories for catalogs stand for two computers here.
use super::*;
use crate::{Database, error};

struct Project {
    root: tempfile::TempDir,
    computers: [tempfile::TempDir; 2],
}

const PATIENCE: owner::Patience = owner::Patience {
    gone: Duration::from_millis(400),
    interval: Duration::from_millis(50),
    beside: Duration::from_millis(600),
    longest: Duration::MAX,
};

impl Project {
    fn new() -> Result<Self> {
        let new = tempfile::tempdir;
        let project = Self {
            root: new()?,
            computers: [new()?, new()?],
        };
        Database::create(project.root.path(), &ProjectConfig::default())?;
        crate::close_idle_connections();
        Ok(project)
    }

    fn enter(&self, computer: usize, use_: Use) -> Result<Home> {
        let mut config = ProjectConfig::default();
        config.storage.catalog_dir = self.computers[computer].path().display().to_string();
        Home::enter_with(self.root.path(), &config, "run", use_, PATIENCE)
    }

    fn copies(&self, computer: usize) -> Result<Copies> {
        let base = own_directory(self.computers[computer].path())?;
        Copies::new(&fs::canonicalize(self.root.path())?, &base)
    }

    fn open(&self) -> Result<Database> {
        Database::open(self.root.path())
    }

    fn note(&self, text: &str) -> Result<()> {
        self.open()?
            .append_event("test", None, text, serde_json::json!({}))
    }

    /// What the catalog of this process says.
    fn notes(&self) -> Result<Vec<String>> {
        let events = self.open()?.list_events(100)?;
        Ok(events
            .into_iter()
            .rev()
            .map(|event| event.message)
            .collect())
    }

    /// End without a word, like a killed process on a computer that is out of reach.
    fn kill(&self, computer: usize, mut home: Home) -> Result<()> {
        let Kind::Shared(shared) = &mut home.kind else {
            panic!("the catalog is not local");
        };
        let mut shared = shared.take().unwrap();
        drop(shared.stop.take());
        let _ = shared.publisher.take().unwrap().join();
        drop(shared);
        // Its process is this one, which lives, so only silence shows its end.
        assert!(Owner::is(&self.copies(computer)?)?);
        Ok(())
    }
}

#[test]
fn the_project_gets_complete_copies_and_other_computers_continue_with_them() -> Result<()> {
    let project = Project::new()?;
    let home = project.enter(0, Use::Write)?;
    assert!(home.is_local());
    let db = project.open()?;
    assert!(!db.path().starts_with(project.root.path()));
    assert_eq!(db.root()?, fs::canonicalize(project.root.path())?);
    assert_eq!(db.canonical_project_root()?, db.root()?);
    project.note("first")?;
    drop(db);
    home.leave()?;
    // One file is all there is, so nothing needs shared memory.
    assert!(project.root.path().join(CATALOG).exists());
    for suffix in ["-wal", "-shm"] {
        assert!(!copies_of(project.root.path(), suffix).exists());
    }

    let home = project.enter(1, Use::Write)?;
    assert_eq!(project.notes()?, ["first"]);
    project.note("second")?;
    home.leave()?;
    // The first computer has an older file of its own, and must not use it.
    let home = project.enter(0, Use::Write)?;
    assert_eq!(project.notes()?, ["first", "second"]);
    home.leave()
}

fn copies_of(root: &Path, suffix: &str) -> PathBuf {
    copies::beside(&root.join(CATALOG), suffix)
}

#[test]
fn while_one_computer_works_others_read_the_last_copy_and_do_not_write() -> Result<()> {
    let project = Project::new()?;
    let home = project.enter(0, Use::Write)?;
    project.note("published")?;
    let copies = project.copies(0)?;
    copies.publish()?;
    project.note("only on the first computer")?;
    let sign = {
        let copies = project.copies(0)?;
        std::thread::spawn(move || {
            for _ in 0..20 {
                Owner::sign(&copies, "run").unwrap();
                std::thread::sleep(Duration::from_millis(50));
            }
        })
    };
    let refused = project
        .enter(1, Use::Write)
        .err()
        .expect("the project is in use");
    assert_eq!(
        error::condition(&refused),
        Some(Condition::ResourceRefused),
        "{refused:#}"
    );
    assert!(format!("{refused:#}").contains("in use on"), "{refused:#}");
    sign.join().unwrap();

    // Both computers are this process, so the catalog of the last one counts.
    let Kind::Shared(Some(shared)) = &home.kind else {
        panic!("the catalog is not local");
    };
    moved(|all| all.clear());
    let reader = project.enter(1, Use::Read)?;
    assert_eq!(project.notes()?, ["published"]);
    let shown = reader.shown().expect("a copy");
    assert!(shown.in_use_by.as_ref().unwrap().contains("rnaa run"));
    project.note("lost")?;
    drop(reader);
    moved(|all| all.push((shared.copies.root().into(), shared.copies.local(CATALOG))));
    assert_eq!(
        project.notes()?,
        ["published", "only on the first computer"]
    );
    home.leave()
}

#[test]
fn a_kill_loses_nothing_here_and_little_elsewhere() -> Result<()> {
    let project = Project::new()?;
    let home = project.enter(0, Use::Write)?;
    project.note("in the project")?;
    project.copies(0)?.publish()?;
    project.note("not yet")?;
    project.kill(0, home)?;
    let home = project.enter(0, Use::Write)?;
    assert_eq!(project.notes()?, ["in the project", "not yet"]);
    project.kill(0, home)?;

    let home = project.enter(1, Use::Write)?;
    assert_eq!(project.notes()?, ["in the project"]);
    // The first computer comes back, and learns that it lost the project.
    let first = project.copies(0)?;
    assert!(!Owner::sign(&first, "run")?);
    assert!(first.publish().is_err());
    home.leave()
}

#[test]
fn a_catalog_that_an_older_version_left_open_is_taken_over_with_its_log() -> Result<()> {
    let project = Project::new()?;
    let old = project.open()?;
    old.append_event("test", None, "in the log", serde_json::json!({}))?;
    let reader = Database::connect_path(old.path())?;
    reader.query_row("SELECT COUNT(*) FROM events", [], |_| Ok(()))?;
    assert!(copies_of(project.root.path(), "-wal").exists());
    let saved = tempfile::tempdir()?;
    for suffix in ["", "-wal"] {
        fs::copy(
            copies_of(project.root.path(), suffix),
            copies_of(saved.path(), suffix),
        )?;
    }
    drop((reader, old));
    crate::close_idle_connections();
    for suffix in ["", "-wal"] {
        fs::copy(
            copies_of(saved.path(), suffix),
            copies_of(project.root.path(), suffix),
        )?;
    }
    let home = project.enter(0, Use::Write)?;
    assert_eq!(project.notes()?, ["in the log"]);
    project.note("new")?;
    home.leave()?;
    assert!(!copies_of(project.root.path(), "-wal").exists());
    // The older version can go on, and then this one again.
    project.note("older version")?;
    crate::close_idle_connections();
    let home = project.enter(0, Use::Write)?;
    assert_eq!(project.notes()?, ["in the log", "new", "older version"]);
    home.leave()
}

#[test]
fn commands_on_one_computer_share_the_catalog() -> Result<()> {
    let project = Project::new()?;
    let first = project.enter(0, Use::Write)?;
    let second = project.enter(0, Use::Read)?;
    assert!(second.shown().is_none());
    project.note("seen by both")?;
    first.leave()?;
    assert!(Owner::is(&project.copies(0)?)?, "the second one goes on");
    moved(|all| all.dedup());
    second.leave()?;
    assert!(!Owner::is(&project.copies(0)?)?);
    let home = project.enter(1, Use::Write)?;
    assert_eq!(project.notes()?, ["seen by both"]);
    home.leave()
}

#[test]
fn a_local_project_keeps_its_catalog_unless_told_otherwise() -> Result<()> {
    let project = Project::new()?;
    let mut config = ProjectConfig::default();
    for setting in ["", IN_PROJECT] {
        config.storage.catalog_dir = setting.into();
        let home = Home::enter(project.root.path(), &config, "run", Use::Write, None)?;
        assert!(!home.is_local() && home.shown().is_none());
        assert_eq!(project.open()?.path(), project.root.path().join(CATALOG));
    }
    assert!(!project.root.path().join(".rnaa_catalog").exists());
    Ok(())
}

#[test]
fn a_command_waits_as_long_as_asked_and_not_longer() -> Result<()> {
    let project = Project::new()?;
    let home = project.enter(0, Use::Write)?;
    let mut config = ProjectConfig::default();
    config.storage.catalog_dir = project.computers[1].path().display().to_string();
    let started = Instant::now();
    let wait = Some(Duration::from_secs(1));
    let root = project.root.path();
    let refused = Home::enter(root, &config, "remove", Use::Write, wait).err();
    let refused = refused.expect("the project is in use");
    assert!(
        error::find::<owner::InUse>(&refused).is_some(),
        "{refused:#}"
    );
    assert!(started.elapsed() < Duration::from_secs(20));
    drop(home);
    Home::enter(root, &config, "remove", Use::Write, wait)?.leave()
}

#[test]
fn a_command_that_hangs_on_this_computer_does_not_hold_up_others_for_ever() -> Result<()> {
    let project = Project::new()?;
    // It has the files, but the project belongs to another computer.
    let copies = project.copies(0)?;
    let hangs = lock_options(true).open(copies.local("users.lock"))?;
    assert!(try_file_lock(&hangs, LockMode::Shared)?);
    let refused = project.enter(0, Use::Write).err().expect("in use");
    assert!(
        format!("{refused:#}").contains("on this computer"),
        "{refused:#}"
    );
    drop(hangs);
    project.enter(0, Use::Write)?.leave()
}
