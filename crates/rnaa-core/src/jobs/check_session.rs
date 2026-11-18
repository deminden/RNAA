//! Reuse a small query-only connection, never a cached ownership decision.
use super::*;
use std::path::Path;
#[cfg(unix)]
use std::{
    fs,
    sync::{Arc, Mutex},
};

#[derive(Debug)]
pub(crate) struct JobCheckSession {
    connection: Connection,
    file: File,
    identity: (u64, u64),
}
#[cfg(unix)]
fn identity(metadata: &fs::Metadata) -> (u64, u64) {
    use std::os::unix::fs::MetadataExt;
    (metadata.dev(), metadata.ino())
}
impl Database {
    /// Each check still reads current cancellation, owner, token and lease rows.
    /// No transaction/read snapshot survives a callback. Publication writes keep
    /// their independent ownership check inside the write transaction.
    #[cfg(unix)]
    pub fn with_job_check_session(&self) -> Result<Self> {
        self.check_job()?;
        let mut scoped = self.clone();
        if let Some(owner) = &self.job
            && !self.has_atomic_session()
            && self.job_checks.is_none()
            && fs::symlink_metadata(self.path())?.is_file()
        {
            let file = File::open(self.path())?;
            let expected = identity(&file.metadata()?);
            let connection = self.connect()?;
            connection.pragma_update(None, "query_only", true)?;
            connection.pragma_update(None, "cache_size", -256)?;
            let session = JobCheckSession {
                connection,
                file,
                identity: expected,
            };
            session.check(self.path(), owner)?;
            scoped.job_checks = Some(Arc::new(Mutex::new(session)));
        }
        Ok(scoped)
    }
    #[cfg(not(unix))]
    pub fn with_job_check_session(&self) -> Result<Self> {
        self.check_job()?;
        Ok(self.clone())
    }
}
impl JobCheckSession {
    pub(crate) fn check(&self, path: &Path, owner: &JobIdentity) -> Result<()> {
        #[cfg(unix)]
        {
            let named = fs::symlink_metadata(path)?;
            if !named.is_file()
                || identity(&named) != self.identity
                || identity(&self.file.metadata()?) != self.identity
            {
                bail!("job ownership catalog was replaced during its query session");
            }
            owner.check(&self.connection)
        }
        #[cfg(not(unix))]
        {
            let _ = (&self.connection, &self.file, self.identity, path, owner);
            bail!("job query sessions are unavailable on this platform")
        }
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    #[test]
    fn repeated_checks_observe_external_cancellation_and_atomic_uncommitted_state() -> Result<()> {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &crate::ProjectConfig::default())?;
        let mut lease =
            JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.unwrap();
        let scoped = lease.database().with_job_check_session()?;
        assert!(scoped.job_checks.is_some());
        for _ in 0..1000 {
            scoped.check_job()?;
        }
        let result: Result<()> = scoped.atomic(|transaction| {
            transaction.check_job()?;
            transaction.cancel_job(lease.attempt_id())?;
            assert!(
                transaction.check_job().is_err(),
                "must see its own uncommitted cancellation"
            );
            bail!("roll back test cancellation")
        });
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("roll back test cancellation")
        );
        scoped.check_job()?;
        assert!(db.cancel_job(lease.attempt_id())?);
        assert!(
            scoped.check_job().is_err(),
            "a reused connection must see external cancellation immediately"
        );
        assert!(scoped.clone().check_job().is_err());
        lease.finish(JobOutcome::Failed, None)?;
        Ok(())
    }
    #[test]
    fn replacing_the_named_catalog_cannot_keep_an_old_connection_authorized() -> Result<()> {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &crate::ProjectConfig::default())?;
        let mut lease =
            JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.unwrap();
        let scoped = lease.database().with_job_check_session()?;
        let saved = root.path().join("original.sqlite");
        fs::rename(db.path(), &saved)?;
        fs::write(db.path(), b"replacement")?;
        // An external replacement is observed by the next real probe.
        let rejected = scoped.check_job_now();
        fs::remove_file(db.path())?;
        fs::rename(saved, db.path())?;
        assert!(
            rejected
                .unwrap_err()
                .to_string()
                .contains("catalog was replaced")
        );
        scoped.check_job()?;
        lease.finish(JobOutcome::Succeeded, None)?;
        assert!(scoped.check_job().is_err());
        Ok(())
    }
}
