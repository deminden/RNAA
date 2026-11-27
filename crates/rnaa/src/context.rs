//! The project handles that stage orchestration passes together.
use anyhow::Result;
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths,
    resources::{ExecutionResources, ReservationOwner},
};

/// Project paths, the job-scoped catalog and the effective configuration.
///
/// Functions take one `ProjectCtx` instead of the three handles separately; a
/// nested step that reads through a derived catalog handle (for example one
/// with inspection limits) builds its own context around that handle.
#[derive(Clone, Copy)]
pub(crate) struct ProjectCtx<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub config: &'a ProjectConfig,
}

impl<'a> ProjectCtx<'a> {
    pub(crate) fn new(
        paths: &'a ProjectPaths,
        db: &'a Database,
        config: &'a ProjectConfig,
    ) -> Self {
        Self { paths, db, config }
    }

    pub(crate) fn open_resources(
        self,
        stage: &str,
        attempt: &str,
        run: Option<&str>,
    ) -> Result<ExecutionResources> {
        ExecutionResources::open(
            &self.config.resources,
            ReservationOwner::new(self.paths.root.canonicalize()?, stage, attempt, run),
        )
    }

    pub(crate) fn with_execution(
        self,
        resources: &'a ExecutionResources,
        fence: &'a Fence<'a>,
    ) -> StageCtx<'a> {
        StageCtx {
            project: self,
            resources,
            fence,
        }
    }
}

/// The project and its existing resource pool and owning cancellation fence.
#[derive(Clone, Copy)]
pub(crate) struct StageCtx<'a> {
    pub project: ProjectCtx<'a>,
    pub resources: &'a ExecutionResources,
    pub fence: &'a Fence<'a>,
}
