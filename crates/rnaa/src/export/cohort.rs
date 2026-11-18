//! Optional, deliberately narrow current-cohort validation for frozen outputs.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths, cohorts::CohortSnapshot, generations::GenerationHead,
};

pub(super) struct Guard {
    snapshot: CohortSnapshot,
    digest: String,
}

impl Guard {
    pub(super) fn capture(
        paths: &ProjectPaths,
        db: &Database,
        config: &ProjectConfig,
        heads: &[GenerationHead],
    ) -> Result<Self> {
        let snapshot = CohortSnapshot::capture(db)?;
        let digest = snapshot.digest()?;
        for head in heads {
            let request = db.scientific_request(&head.request_sha256)?.context("selected generation lacks a verified scientific request; cannot check current cohort")?;
            if request.dependencies.get("active_cohort") != Some(&digest) {
                bail!(
                    "selected {} generation does not match the current active cohort",
                    head.output_group.as_str()
                );
            }
        }
        let guard = Self { snapshot, digest };
        guard.verify(paths, db, config)?;
        Ok(guard)
    }

    pub(super) fn digest(&self) -> &str {
        &self.digest
    }

    pub(super) fn verify(
        &self,
        paths: &ProjectPaths,
        db: &Database,
        config: &ProjectConfig,
    ) -> Result<()> {
        self.snapshot.verify_catalog(db)?;
        let persisted: ProjectConfig = serde_json::from_str(&db.project()?.config_json)?;
        let disk = db.load_inspection_config(&paths.config_path)?;
        for observed in [config, &persisted, &disk] {
            self.snapshot.verify_config(observed)?;
            db.verify_cohort_config(observed)?;
        }
        Ok(())
    }
}

#[cfg(all(test, any(target_os = "macos", target_os = "linux")))]
mod tests {
    use super::*;
    use rnaa_core::jobs::{JobLease, JobOutcome};
    use std::fs;

    #[test]
    fn configuration_growth_at_publication_preserves_staging() -> Result<()> {
        use std::io::Write;
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        let config = ProjectConfig::default();
        config.save(&paths.config_path)?;
        let db = Database::create(root.path(), &config)?;
        let plan = db
            .analysis_metadata_plan_with_cohort(true)?
            .with_config_file(&paths.config_path)?;
        let mut lease = JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Export, None, &[])?
            .context("missing lease")?;
        let bounded = lease.database().with_inspection_limits(plan.limits)?;
        let guard = Guard::capture(&paths, &bounded, &config, &[])?;
        let staged = root.path().join("staged");
        let destination = root.path().join("published");
        fs::create_dir(&staged)?;
        fs::write(staged.join("result"), b"keep")?;
        fs::OpenOptions::new()
            .append(true)
            .open(&paths.config_path)?
            .write_all(b"\n# grew after admission\n")?;
        let result =
            super::super::publication::publish(&bounded, &staged, &destination, |transaction| {
                guard.verify(&paths, transaction, &config)
            });
        assert!(result.is_err());
        assert!(!destination.exists());
        assert_eq!(fs::read(staged.join("result"))?, b"keep");
        lease.finish(JobOutcome::Failed, Some("configuration growth"))?;
        Ok(())
    }

    #[test]
    fn changed_catalog_at_publication_restores_staging() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let paths = ProjectPaths::new(temp.path());
        let config = ProjectConfig::default();
        config.save(&paths.config_path)?;
        let db = Database::create(&paths.root, &config)?;
        let mut lease = JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Export, None, &[])?
            .context("missing export lease")?;
        let owned = lease.database();
        let guard = Guard::capture(&paths, &owned, &config, &[])?;
        let staged = paths.root.join("staged");
        let destination = paths.root.join("published");
        fs::create_dir(&staged)?;
        fs::write(staged.join("data"), b"unchanged")?;
        let mut changed = config.clone();
        changed.resolver.fields.push("changed".into());
        db.set_project_config(&changed)?;
        let result =
            super::super::publication::publish(&owned, &staged, &destination, |transaction| {
                guard.verify(&paths, transaction, &config)
            });
        assert!(result.is_err());
        assert!(!destination.exists());
        assert_eq!(fs::read(staged.join("data"))?, b"unchanged");
        lease.finish(JobOutcome::Failed, Some("test"))?;
        Ok(())
    }
}
