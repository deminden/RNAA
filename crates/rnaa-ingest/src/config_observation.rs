//! Observe the scientific settings used to select an ingest source.
use anyhow::{Context, Result};
use rnaa_storage::{Database, Fence, ProjectConfig, ProjectPaths, error::Condition};

pub(crate) struct ConfigObservation<Policy> {
    catalog: Policy,
    disk: Option<Policy>,
    select: fn(&ProjectConfig) -> Policy,
    setting: &'static str,
}

impl<Policy: PartialEq> ConfigObservation<Policy> {
    pub(crate) fn capture(
        db: &Database,
        config: &ProjectConfig,
        select: fn(&ProjectConfig) -> Policy,
        setting: &'static str,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        Ok(Self {
            catalog: select(config),
            disk: match db.config_file_baseline() {
                Some(baseline) => Some(select(baseline)),
                None => Self::disk_config(db, fence)?.as_ref().map(select),
            },
            select,
            setting,
        })
    }

    fn disk_config(db: &Database, fence: &Fence<'_>) -> Result<Option<ProjectConfig>> {
        let root = db.path().parent().context("database has no project root")?;
        let path = ProjectPaths::new(root).config_path;
        path.exists()
            .then(|| db.load_inspection_config(&path, fence))
            .transpose()
    }

    pub(crate) fn verify_catalog(&self, db: &Database) -> Result<()> {
        if (self.select)(&db.catalog_config()?) != self.catalog {
            return Err(Condition::InputChanged.with_message(format_args!(
                "{} changed during the attempt; retry",
                self.setting
            )));
        }
        Ok(())
    }

    pub(crate) fn verify_current(&self, db: &Database, fence: &Fence<'_>) -> Result<()> {
        self.verify_catalog(db)?;
        if Self::disk_config(db, fence)?.as_ref().map(self.select) != self.disk {
            return Err(Condition::InputChanged.with_message(format_args!(
                "{} changed on disk during the attempt; retry",
                self.setting
            )));
        }
        Ok(())
    }
}
