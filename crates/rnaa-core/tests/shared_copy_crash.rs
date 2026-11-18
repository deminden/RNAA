//! Actual copy handoffs in a separate process from parallel library lock tests.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig,
    shared_store::{GcOptions, SharedStore},
};
use rusqlite::{Connection, OpenFlags, OptionalExtension};
use serde::Deserialize;
#[cfg(unix)]
use std::os::unix::fs::MetadataExt;
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

#[derive(Debug, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
struct Identity {
    device: u64,
    inode: u64,
}
fn identity(path: &Path) -> Result<Identity> {
    let meta = path.symlink_metadata()?;
    assert!(!meta.file_type().is_symlink());
    #[cfg(unix)]
    {
        Ok(Identity {
            device: meta.dev(),
            inode: meta.ino(),
        })
    }
    #[cfg(not(unix))]
    {
        bail!("copy crash qualification requires Unix identity metadata")
    }
}
fn intent(store: &SharedStore, hash: &str) -> Result<Option<(String, Option<Identity>)>> {
    let conn = Connection::open_with_flags(
        store.root().join("catalog.sqlite3"),
        OpenFlags::SQLITE_OPEN_READ_ONLY,
    )?;
    let row = conn
        .query_row(
            "SELECT state,file_identity_json FROM blob_copies WHERE sha256=?1",
            [hash],
            |r| Ok((r.get::<_, String>(0)?, r.get::<_, Option<String>>(1)?)),
        )
        .optional()?;
    row.map(|(state, file)| Ok((state, file.map(|s| serde_json::from_str(&s)).transpose()?)))
        .transpose()
}
fn directory(store: &SharedStore, hash: &str) -> PathBuf {
    blob(store, hash)
        .parent()
        .unwrap()
        .join(format!(".copy-{hash}"))
}
fn blob(store: &SharedStore, hash: &str) -> PathBuf {
    store
        .root()
        .join("blobs/sha256")
        .join(&hash[..2])
        .join(&hash[2..4])
        .join(hash)
}
fn gc() -> GcOptions {
    GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    }
}

#[test]
fn crash_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_COPY_CRASH_ROOT") else {
        return Ok(());
    };
    let root = PathBuf::from(root);
    let phase = std::env::var("RNAA_COPY_CRASH_PHASE")?;
    let store = SharedStore::open(&root.join("store"))?;
    let db = Database::open(&root.join("project"))?;
    let source = root.join("project/values.h5");
    let hash = rnaa_core::util::compute_sha256(&source)?;
    let bytes = source.metadata()?.len();
    store.prepare_checked(&db, &source, &hash, bytes, &|| {
        let Some((state, _)) = intent(&store, &hash)? else {
            return Ok(());
        };
        let dir = directory(&store, &hash);
        let part = dir.join("values.part");
        let target = blob(&store, &hash);
        let ready = match phase.as_str() {
            "intent" => state == "PREPARED" && !dir.exists(),
            "unrecorded" => state == "PREPARED" && part.exists(),
            "owned" => state == "WRITING" && part.metadata().is_ok_and(|m| m.len() == 0),
            "partial" => {
                state == "WRITING"
                    && part
                        .metadata()
                        .is_ok_and(|m| m.len() > 0 && m.len() < bytes)
            }
            "two_names" => state == "WRITING" && part.exists() && target.exists(),
            "unlinked" => state == "WRITING" && !part.exists() && target.exists(),
            "installed" => state == "INSTALLED" && dir.exists(),
            "cleaned" => state == "INSTALLED" && !dir.exists(),
            _ => bail!("invalid child phase"),
        };
        if ready {
            fs::write(root.join("copy-ready"), phase.as_bytes())?;
            loop {
                std::thread::park();
            }
        }
        Ok(())
    })?;
    bail!("copy child did not stop at requested handoff")
}
struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
#[test]
fn killed_copies_resume_known_handoffs_and_preserve_the_unrecorded_creation_gap() -> Result<()> {
    for phase in [
        "intent",
        "unrecorded",
        "owned",
        "partial",
        "two_names",
        "unlinked",
        "installed",
        "cleaned",
    ] {
        let root = tempfile::tempdir()?;
        let store = SharedStore::open(&root.path().join("store"))?;
        let project = root.path().join("project");
        fs::create_dir(&project)?;
        let db = Database::create(&project, &ProjectConfig::default())?;
        let source = project.join("values.h5");
        let values = (0..256 * 1024).map(|n| (n % 251) as u8).collect::<Vec<_>>();
        fs::write(&source, &values)?;
        let hash = rnaa_core::util::compute_sha256(&source)?;
        let stderr = root.path().join("child.stderr");
        let mut child = Worker(
            Command::new(std::env::current_exe()?)
                .args(["--exact", "shared_copy_crash::crash_worker", "--nocapture"])
                .env("RNAA_COPY_CRASH_ROOT", root.path())
                .env("RNAA_COPY_CRASH_PHASE", phase)
                .stdout(Stdio::null())
                .stderr(File::create(&stderr)?)
                .spawn()?,
        );
        let start = Instant::now();
        while !root.path().join("copy-ready").exists() {
            assert!(
                child.0.try_wait()?.is_none(),
                "{phase}: {}",
                fs::read_to_string(&stderr)?
            );
            assert!(start.elapsed() < Duration::from_secs(15), "{phase}");
            std::thread::sleep(Duration::from_millis(5));
        }
        assert_eq!(store.gc(gc())?.entries[0].action, "held_busy");
        child.0.kill()?;
        child.0.wait()?;
        assert_eq!(store.gc(gc())?.entries[0].action, "held_copy");
        let dir = directory(&store, &hash);
        if phase == "unrecorded" {
            let id = identity(&dir)?;
            assert!(
                store
                    .prepare(&db, &source, &hash, values.len() as u64)
                    .is_err()
            );
            assert_eq!(identity(&dir)?, id);
            assert!(dir.join("values.part").exists());
        } else {
            let prior = intent(&store, &hash)?.context("durable copy intent")?.1;
            let publication = store.prepare(&db, &source, &hash, values.len() as u64)?;
            let path = Path::new(&publication.record().storage_path);
            if let Some(id) = prior {
                assert_eq!(identity(path)?, id, "{phase}");
            }
            assert_eq!(fs::read(path)?, values, "{phase}");
            assert_eq!(fs::read(&source)?, values, "{phase}");
            assert!(intent(&store, &hash)?.is_none());
            assert!(!dir.exists());
            #[cfg(unix)]
            assert_eq!(path.symlink_metadata()?.nlink(), 1);
        }
    }
    Ok(())
}
