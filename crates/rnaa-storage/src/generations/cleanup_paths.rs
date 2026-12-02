//! Validate cleanup locations and complete recoverable directory moves.
use super::*;
use crate::filesystem::sync_parent;
use crate::util::{now_ms, trash_deadline_ms};
use std::{fs::File, io::ErrorKind, path::Component};

#[derive(Debug, Clone, Copy)]
pub struct CollectionOptions {
    pub apply: bool,
    pub purge_expired: bool,
    pub trash_days: u64,
}

#[derive(Debug, Serialize)]
pub struct CleanupReport<Entry> {
    #[serde(skip_serializing_if = "Option::is_none")]
    schema_version: Option<u32>,
    pub applied: bool,
    pub busy: bool,
    pub entries: Vec<Entry>,
    pub errors: Vec<String>,
}

impl<Entry> CleanupReport<Entry> {
    pub(super) fn new(applied: bool, schema_version: Option<u32>) -> Self {
        Self {
            schema_version,
            applied,
            busy: false,
            entries: Vec::new(),
            errors: Vec::new(),
        }
    }

    pub(super) fn lock(
        &mut self,
        db: &Database,
        trash_days: u64,
    ) -> Result<Option<(File, Database)>> {
        trash_deadline_ms(now_ms()?, trash_days)?;
        let locked = super::pins::maintenance_database(db)?;
        self.busy = locked.is_none();
        Ok(locked)
    }
}

#[derive(Clone, Copy)]
pub(super) enum DirectoryMode {
    Required,
    AllowMissing,
    Create,
}

impl DirectoryMode {
    pub(super) fn for_creation(create: bool) -> Self {
        if create {
            Self::Create
        } else {
            Self::AllowMissing
        }
    }

    fn check(self, path: &Path) -> Result<()> {
        match path.symlink_metadata() {
            Ok(metadata) if metadata.is_dir() => {}
            Ok(_) => bail!("cleanup paths require real directories: {}", path.display()),
            Err(error) if error.kind() == ErrorKind::NotFound => match self {
                Self::Required => return Err(error.into()),
                Self::AllowMissing => {}
                Self::Create => {
                    fs::create_dir(path)?;
                    sync_parent(path)?;
                }
            },
            Err(error) => return Err(error.into()),
        }
        Ok(())
    }
}

pub(super) fn directory(db: &Database, relative: &Path, mode: DirectoryMode) -> Result<PathBuf> {
    let mut path = db.canonical_project_root()?;
    for part in relative.components() {
        let Component::Normal(name) = part else {
            bail!("invalid cleanup path");
        };
        path.push(name);
        mode.check(&path)?;
    }
    Ok(path)
}

pub(super) fn container(
    db: &Database,
    id: &str,
    trash: Option<&str>,
    mode: DirectoryMode,
) -> Result<PathBuf> {
    uuid::Uuid::parse_str(id).context("invalid generation cleanup identity")?;
    let path = directory(db, Path::new(trash.unwrap_or(".rnaa_generations")), mode)?.join(id);
    DirectoryMode::AllowMissing.check(&path)?;
    Ok(path)
}

pub(super) fn receipt_path(
    db: &Database,
    id: &str,
    parent: &str,
    create: bool,
    description: &str,
) -> Result<PathBuf> {
    uuid::Uuid::parse_str(id)?;
    let path = directory(db, Path::new(parent), DirectoryMode::for_creation(create))?
        .join(format!("{id}.json"));
    if path
        .symlink_metadata()
        .is_ok_and(|metadata| !metadata.is_file())
    {
        bail!("{description} must be a regular file");
    }
    Ok(path)
}

#[cfg(all(test, any(target_os = "macos", target_os = "linux")))]
#[test]
fn retirement_move_preserves_a_destination_created_after_inspection() -> Result<()> {
    use crate::filesystem::{recover_move, rename_durable};
    let root = tempfile::tempdir()?;
    let source = root.path().join("source");
    let target = root.path().join("target");
    fs::create_dir(&source)?;
    fs::write(source.join("payload"), b"preserve me")?;
    assert!(
        recover_move(
            &source,
            &target,
            |_| fs::create_dir(&target).context("fixture target"),
            rename_durable,
            "ambiguous"
        )
        .is_err()
    );
    assert_eq!(fs::read(source.join("payload"))?, b"preserve me");
    assert!(fs::read_dir(target)?.next().is_none());
    Ok(())
}
