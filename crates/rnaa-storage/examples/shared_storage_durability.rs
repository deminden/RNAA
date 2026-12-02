//! Disposable fixture for shared-store recovery across a device interruption.
use anyhow::{Context, Result, bail, ensure};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectConfig,
    shared_store::{GcOptions, SharedStore},
};
use rusqlite::{Connection, OpenFlags};
use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
};

const COPY_PHASES: [&str; 8] = [
    "intent",
    "unrecorded",
    "owned",
    "partial",
    "two_names",
    "unlinked",
    "installed",
    "cleaned",
];
const COLLECTION: [(&str, &str, &str); 3] = [
    ("trash", "TRASHING", "TRASHED"),
    ("restore", "RESTORING", "LIVE"),
    ("purge", "DELETING", "DELETED"),
];
const PROTECTED: &[u8] = b"existing committed owner";
const UNINDEXED: &[u8] = b"unindexed bytes must remain";

struct Case {
    root: PathBuf,
    store: SharedStore,
    project: Database,
}

impl Case {
    fn create(root: &Path) -> Result<Self> {
        ensure!(root.is_dir() && !root.is_symlink(), "invalid fixture root");
        let project_path = root.join("project");
        fs::create_dir(&project_path)?;
        let case = Self {
            root: root.into(),
            store: SharedStore::open(&root.join("store"))?,
            project: Database::create(&project_path, &ProjectConfig::default())?,
        };
        fs::write(case.store.root().join("unindexed-canary"), UNINDEXED)?;
        fs::write(case.source(), payload())?;
        let protected = project_path.join("protected.h5");
        fs::write(&protected, PROTECTED)?;
        let witness = ManifestArtifact::snapshot("PROTECTED", &protected)?;
        let publication = case
            .store
            .prepare(&case.project, &witness, &Fence::never())?;
        let mut record = ArtifactRecord::local(
            case.project.project_id(),
            None,
            ArtifactKind::QuantAbundanceH5,
            witness,
        );
        record.blob_id = Some(publication.record().blob_id.clone());
        record.shared_path = Some(publication.record().storage_path.clone());
        case.project.record_artifact(&record)?;
        publication.finish()?;
        Ok(case)
    }

    fn open(root: &Path) -> Result<Self> {
        ensure!(root.is_dir() && !root.is_symlink(), "invalid fixture root");
        // Check the existing files before the constructors can initialize a catalog.
        integrity(&root.join("project/state.sqlite"))?;
        integrity(&root.join("store/catalog.sqlite3"))?;
        Ok(Self {
            root: root.into(),
            store: SharedStore::open(&root.join("store"))?,
            project: Database::open(&root.join("project"))?,
        })
    }

    fn source(&self) -> PathBuf {
        self.root.join("project/values.h5")
    }

    fn witness(&self) -> Result<ManifestArtifact> {
        let source = self.source();
        assert_eq!(fs::read(&source)?, payload());
        ManifestArtifact::snapshot("FIXTURE", &source)
    }

    fn prepare(
        &self,
        witness: &ManifestArtifact,
    ) -> Result<rnaa_storage::shared_store::BlobPublication> {
        self.store.prepare(&self.project, witness, &Fence::never())
    }

    fn verify_protected(&self, sha: &str) -> Result<()> {
        let status = self.store.status()?;
        let protected = status
            .iter()
            .find(|entry| entry.sha256 != sha)
            .context("protected blob")?;
        assert_eq!(protected.owners, 1);
        assert_eq!(protected.state, "LIVE");
        let read = self
            .store
            .pin(&protected.sha256, "durability verification")?;
        assert_eq!(fs::read(&read.record().storage_path)?, PROTECTED);
        assert_eq!(fs::read(self.root.join("project/protected.h5"))?, PROTECTED);
        assert_eq!(
            fs::read(self.store.root().join("unindexed-canary"))?,
            UNINDEXED
        );
        assert_eq!(fs::read(self.source())?, payload());
        integrity(&self.root.join("project/state.sqlite"))?;
        integrity(&self.store.root().join("catalog.sqlite3"))?;
        Ok(())
    }
}

fn payload() -> Vec<u8> {
    (0..256 * 1024).map(|offset| (offset % 251) as u8).collect()
}

fn integrity(path: &Path) -> Result<Connection> {
    let db = Connection::open_with_flags(
        path,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
    )?;
    let rows = db
        .prepare("PRAGMA integrity_check")?
        .query_map([], |row| row.get::<_, String>(0))?
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(rows, ["ok"]);
    let violations: i64 =
        db.query_row("SELECT count(*) FROM pragma_foreign_key_check", [], |row| {
            row.get(0)
        })?;
    assert_eq!(violations, 0);
    Ok(db)
}

fn initialize(root: &Path) -> Result<()> {
    for phase in COPY_PHASES {
        let path = root.join(format!("copy-{phase}"));
        fs::create_dir(&path)?;
        Case::create(&path)?;
    }
    for (operation, _, _) in COLLECTION {
        for boundary in ["before", "after"] {
            let path = root.join(format!("{operation}-{boundary}"));
            fs::create_dir(&path)?;
            let case = Case::create(&path)?;
            let witness = case.witness()?;
            let copy = case.prepare(&witness)?;
            fs::write(path.join("managed-live-path"), &copy.record().storage_path)?;
            fs::write(path.join("orphan-digest"), &witness.checksum)?;
            drop(copy);
            if operation != "trash" {
                assert!(case.store.gc(gc(false))?.errors.is_empty());
            }
        }
    }
    Ok(())
}

fn gc(purge_expired: bool) -> GcOptions {
    GcOptions {
        apply: true,
        purge_expired,
        trash_days: 0,
    }
}

fn execute(case: &Case, operation: &str) -> Result<()> {
    match operation {
        "restore" => case
            .store
            .restore(&fs::read_to_string(case.root.join("orphan-digest"))?),
        "trash" | "purge" => {
            let report = case.store.gc(gc(operation == "purge"))?;
            ensure!(report.errors.is_empty(), "{:?}", report.errors);
            Ok(())
        }
        _ => bail!("invalid collection operation"),
    }
}

fn copy_trial(case: &Case, phase: &str) -> Result<Value> {
    let witness = case.witness()?;
    let sha = &witness.checksum;
    let target = case
        .store
        .root()
        .join("blobs/sha256")
        .join(&sha[..2])
        .join(&sha[2..4])
        .join(sha);
    let staging = target.with_file_name(format!(".copy-{sha}"));
    let catalog = integrity(&case.store.root().join("catalog.sqlite3"))?;
    let (state, recorded): (String, Option<String>) = catalog.query_row(
        "SELECT state,file_identity_json FROM blob_copies WHERE sha256=?1",
        [sha],
        |row| Ok((row.get(0)?, row.get(1)?)),
    )?;
    let inode = recorded
        .as_deref()
        .map(serde_json::from_str::<Value>)
        .transpose()?
        .map(|record| record["inode"].as_u64().context("missing recorded inode"))
        .transpose()?;
    let observed = json!({"intent":state,"part":staging.join("values.part").is_file(),
                        "target":target.is_file(),"recorded_inode":inode});
    let collected = case.store.gc(gc(false))?;
    assert!(collected.errors.is_empty());
    assert_eq!(
        collected
            .entries
            .iter()
            .find(|entry| entry.sha256 == *sha)
            .context("copy intent remains a collection root")?
            .action,
        "held_copy"
    );
    let staging_before = staging
        .symlink_metadata()
        .ok()
        .map(|meta| inode_number(&meta))
        .transpose()?;
    let publication = case.prepare(&witness);
    let outcome = if phase == "unrecorded" && staging_before.is_some() {
        assert!(publication.is_err());
        assert_eq!(
            staging_before,
            Some(inode_number(&staging.symlink_metadata()?)?)
        );
        assert!(!target.exists());
        "held_unowned_staging"
    } else {
        let publication = publication?;
        assert_eq!(Path::new(&publication.record().storage_path), target);
        if let Some(recorded) = inode {
            assert_eq!(inode_number(&target.symlink_metadata()?)?, recorded);
        }
        assert_eq!(fs::read(&target)?, payload());
        assert!(!staging.exists());
        let remains: bool = catalog.query_row(
            "SELECT EXISTS(SELECT 1 FROM blob_copies WHERE sha256=?1)",
            [sha],
            |row| row.get(0),
        )?;
        assert!(!remains);
        "resumed_exactly"
    };
    case.verify_protected(sha)?;
    Ok(json!({"phase":phase,"before_recovery":observed,"result":outcome,"sha256":sha}))
}

#[cfg(unix)]
fn inode_number(metadata: &fs::Metadata) -> Result<u64> {
    use std::os::unix::fs::MetadataExt;
    ensure!(!metadata.is_symlink(), "fixture replaced with a symlink");
    Ok(metadata.ino())
}

#[cfg(not(unix))]
fn inode_number(_: &fs::Metadata) -> Result<u64> {
    bail!("durability verification requires Unix inode identities")
}

fn collect_trial(
    case: &Case,
    operation: &str,
    boundary: &str,
    pending: &str,
    terminal: &str,
) -> Result<Value> {
    let sha = fs::read_to_string(case.root.join("orphan-digest"))?;
    let live = PathBuf::from(fs::read_to_string(case.root.join("managed-live-path"))?);
    let trash = case.store.root().join("trash").join(format!("{sha}.blob"));
    let status = case.store.status()?;
    assert_eq!(
        status
            .iter()
            .find(|entry| entry.sha256 == sha)
            .context("interrupted orphan")?
            .state,
        pending
    );
    let names = (live.is_file(), trash.is_file());
    if operation == "purge" {
        assert!(!names.0);
    } else {
        assert_ne!(names.0, names.1);
    }
    if boundary == "before" {
        assert_eq!(names, (operation == "trash", operation != "trash"));
    }
    for path in [&live, &trash] {
        if path.is_file() {
            assert_eq!(fs::read(path)?, payload());
        }
    }
    execute(case, operation)?;
    let status = case.store.status()?;
    let orphan = status
        .iter()
        .find(|entry| entry.sha256 == sha)
        .context("recovered orphan")?;
    assert_eq!(orphan.state, terminal);
    assert_eq!(orphan.owners, 0);
    assert_eq!(
        (live.is_file(), trash.is_file()),
        (operation == "restore", operation == "trash")
    );
    for path in [&live, &trash] {
        if path.is_file() {
            assert_eq!(fs::read(path)?, payload());
        }
    }
    case.verify_protected(&sha)?;
    Ok(
        json!({"operation":operation,"boundary":boundary,"before_recovery":names,
             "state_after_recovery":terminal,"sha256":sha}),
    )
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let command = args.next().context("missing command")?;
    let root = PathBuf::from(args.next().context("missing fixture root")?).canonicalize()?;
    match command.to_str() {
        Some("execute") => {
            let operation = args.next().context("missing collection operation")?;
            let name = root
                .file_name()
                .and_then(|name| name.to_str())
                .context("fixture case")?;
            let operation = operation.to_str().context("collection operation")?;
            ensure!(
                name == format!("{operation}-before") || name == format!("{operation}-after"),
                "unknown fixture case"
            );
            ensure!(
                root.parent()
                    .and_then(Path::file_name)
                    .is_some_and(|name| name == "rnaa-durability-fixture"),
                "disposable fixture required"
            );
            execute(&Case::open(&root)?, operation)
        }
        Some("init" | "recover") => {
            ensure!(
                root.file_name()
                    .is_some_and(|name| name == "rnaa-durability-fixture"),
                "disposable fixture required"
            );
            if command == "init" {
                ensure!(root.read_dir()?.next().is_none(), "fixture must be empty");
                return initialize(&root);
            }
            for phase in COPY_PHASES {
                println!(
                    "{}",
                    copy_trial(&Case::open(&root.join(format!("copy-{phase}")))?, phase)?
                );
            }
            for (operation, pending, terminal) in COLLECTION {
                for boundary in ["before", "after"] {
                    let case = Case::open(&root.join(format!("{operation}-{boundary}")))?;
                    println!(
                        "{}",
                        collect_trial(&case, operation, boundary, pending, terminal)?
                    );
                }
            }
            Ok(())
        }
        _ => bail!("expected init, execute, or recover"),
    }
}
