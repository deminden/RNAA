//! Preserve catalog-owned leftovers from interrupted exports without deleting data.
use anyhow::{Context, Result, bail};
use rnaa_runtime::file_identity::InodeIdentity;
use rnaa_storage::{
    Database, ProjectPaths,
    export_recovery::{ExportRecovery, PendingExport},
};
use std::{fs, path::Path};

#[cfg(unix)]
fn identity(metadata: &fs::Metadata) -> InodeIdentity {
    InodeIdentity::of(metadata)
}

#[cfg(not(unix))]
fn identity(_metadata: &fs::Metadata) -> InodeIdentity {
    InodeIdentity {
        device: 0,
        inode: 0,
    }
}

pub(super) fn register(db: &Database, path: &Path) -> Result<()> {
    let metadata = path.symlink_metadata()?;
    if !metadata.is_dir() || metadata.file_type().is_symlink() {
        bail!("export staging path is not a real directory");
    }
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .context("invalid export staging name")?;
    db.register_export_stage(name, identity(&metadata))
}

fn probe(path: &Path, record: &PendingExport) -> Result<Option<bool>> {
    match path.symlink_metadata() {
        Ok(metadata) => Ok(Some(
            metadata.is_dir()
                && !metadata.file_type().is_symlink()
                && identity(&metadata) == record.identity,
        )),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error.into()),
    }
}

pub(super) fn reconcile(paths: &ProjectPaths, db: &Database) -> Result<()> {
    match paths.exports_dir.symlink_metadata() {
        Ok(meta) if !meta.is_dir() || meta.file_type().is_symlink() => {
            bail!("export directory must be a real directory")
        }
        Ok(_) => {}
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => return Err(error.into()),
    }
    for record in db.pending_export_recovery()? {
        db.check_job()?;
        let staged = paths.exports_dir.join(&record.staged_name);
        let published = paths.exports_dir.join(record.published_name());
        let recovered = paths.exports_dir.join(record.recovered_name());
        let result = match (
            probe(&staged, &record)?,
            probe(&recovered, &record)?,
            probe(&published, &record)?,
        ) {
            (Some(true), None, None) => {
                super::publication::rename_exclusive(&staged, &recovered)?;
                tracing::warn!(attempt = %record.attempt_id, stage = %record.stage, path = %recovered.display(), "interrupted export preserved for inspection");
                ExportRecovery::Recovered
            }
            (None, Some(true), None) => ExportRecovery::Recovered,
            (None, None, Some(true)) => {
                tracing::warn!(attempt = %record.attempt_id, stage = %record.stage, path = %published.display(), "complete export remained after interrupted publication; inspect before use");
                ExportRecovery::Orphaned
            }
            (None, None, None) => ExportRecovery::Missing,
            _ => {
                tracing::warn!(attempt = %record.attempt_id, stage = %record.stage, "export recovery held because directory identity or destination changed");
                continue;
            }
        };
        db.finish_export_recovery(&record, result)?;
    }
    Ok(())
}

#[cfg(all(test, any(target_os = "macos", target_os = "linux")))]
mod tests {
    use super::*;
    use rnaa_storage::{
        ProjectConfig,
        jobs::{JobLease, JobOutcome},
    };

    #[test]
    fn interrupted_directories_are_preserved_and_conflicts_are_held() -> Result<()> {
        const CHILD_ROOT: &str = "RNAA_TEST_EXPORT_RECOVERY_ROOT";
        if let Some(root) = std::env::var_os(CHILD_ROOT) {
            let paths = ProjectPaths::new(root);
            let db = Database::open(&paths.root)?;
            let lease =
                JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
                    .context("missing child lease")?;
            let name = format!(".rnaa-export-{}-fixture", lease.attempt_id());
            let staged = paths.exports_dir.join(name);
            fs::create_dir(&staged)?;
            fs::write(staged.join("data"), b"preserve me")?;
            register(&lease.database(), &staged)?;
            if std::env::var_os("RNAA_TEST_EXPORT_RENAMED").is_some() {
                super::super::publication::rename_exclusive(
                    &staged,
                    &paths.exports_dir.join(
                        staged
                            .file_name()
                            .unwrap()
                            .to_str()
                            .unwrap()
                            .trim_start_matches('.'),
                    ),
                )?;
            }
            std::process::exit(73);
        }

        for scenario in ["staged", "recovery_move", "published"] {
            let renamed = scenario == "published";
            let temp = tempfile::tempdir()?;
            let paths = ProjectPaths::new(temp.path());
            fs::create_dir(&paths.exports_dir)?;
            let db = Database::create(&paths.root, &ProjectConfig::default())?;
            let mut child = std::process::Command::new(std::env::current_exe()?);
            child.arg("--exact").arg("export::recovery::tests::interrupted_directories_are_preserved_and_conflicts_are_held").env(CHILD_ROOT, &paths.root);
            if renamed {
                child.env("RNAA_TEST_EXPORT_RENAMED", "1");
            }
            assert_eq!(child.status()?.code(), Some(73));
            let previous = db
                .list_job_attempts(10)?
                .pop()
                .context("missing child attempt")?;
            assert_eq!(
                db.recover_jobs_with(|| Ok(previous.lease_expires_ms - 1))?,
                0
            );
            assert_eq!(db.recover_jobs_with(|| Ok(previous.lease_expires_ms))?, 1);
            let mut lease =
                JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Survey, None, &[])?
                    .context("missing recovery lease")?;
            let owned = lease.database();
            let mut stale = owned
                .pending_export_recovery()?
                .pop()
                .context("missing recovery record")?;
            stale.identity.inode ^= 1;
            assert!(
                owned
                    .finish_export_recovery(&stale, ExportRecovery::Recovered)
                    .is_err()
            );
            assert_eq!(owned.pending_export_recovery()?.len(), 1);
            let staged_name = format!(".rnaa-export-{}-fixture", previous.attempt_id);
            let staged = paths.exports_dir.join(&staged_name);
            let recovered = paths
                .exports_dir
                .join(format!(".rnaa-recovered-{}", &staged_name[1..]));
            let published = paths.exports_dir.join(&staged_name[1..]);
            let unknown = paths
                .exports_dir
                .join(".rnaa-export-00000000-0000-4000-8000-000000000001-unknown");
            fs::create_dir(&unknown)?;
            if !renamed {
                fs::create_dir(&recovered)?;
                fs::write(recovered.join("other"), b"unrelated")?;
                reconcile(&paths, &owned)?;
                assert_eq!(fs::read(staged.join("data"))?, b"preserve me");
                assert_eq!(fs::read(recovered.join("other"))?, b"unrelated");
                assert_eq!(owned.pending_export_recovery()?.len(), 1);
                fs::remove_dir_all(&recovered)?;
                let displaced = paths.exports_dir.join("user-preserved-original");
                fs::rename(&staged, &displaced)?;
                fs::create_dir(&staged)?;
                fs::write(staged.join("other"), b"replacement")?;
                reconcile(&paths, &owned)?;
                assert_eq!(fs::read(staged.join("other"))?, b"replacement");
                assert_eq!(owned.pending_export_recovery()?.len(), 1);
                fs::remove_dir_all(&staged)?;
                fs::rename(&displaced, &staged)?;
                if scenario == "recovery_move" {
                    super::super::publication::rename_exclusive(&staged, &recovered)?;
                }
            }
            reconcile(&paths, &owned)?;
            let result = if renamed { &published } else { &recovered };
            assert_eq!(fs::read(result.join("data"))?, b"preserve me");
            assert!(unknown.is_dir());
            assert!(!staged.exists());
            assert!(owned.pending_export_recovery()?.is_empty());
            reconcile(&paths, &owned)?;
            lease.finish(JobOutcome::Succeeded, None)?;
        }
        Ok(())
    }
}
