//! The project handles that stage orchestration passes together.
use anyhow::Result;
use rnaa_core::{Database, ProjectConfig, ProjectPaths};

/// Project paths, the job-scoped catalog and the effective configuration.
///
/// Functions take one `StageCtx` instead of the three handles separately; a
/// nested step that reads through a derived catalog handle (for example one
/// with inspection limits) builds its own context around that handle.
#[derive(Clone, Copy)]
pub(crate) struct StageCtx<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub config: &'a ProjectConfig,
}

impl<'a> StageCtx<'a> {
    pub(crate) fn new(
        paths: &'a ProjectPaths,
        db: &'a Database,
        config: &'a ProjectConfig,
    ) -> Self {
        Self { paths, db, config }
    }

    /// The job's cancellation and ownership fence.
    pub(crate) fn check(&self) -> Result<()> {
        self.db.check_job()
    }
}
