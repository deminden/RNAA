//! Current-source revalidation under standalone or combined consumer admission.
use super::*;

impl ExtractionSource {
    /// Additional capacity beyond the small resident source witness. Include
    /// this request in the consumer's complete atomic publication bundle.
    pub fn verification_request(&self) -> ResourceRequest {
        ResourceRequest::compute(
            1,
            self.inspection_memory
                .saturating_sub(self._metadata.snapshot().requested.memory_bytes),
        )
    }

    /// Verify under a consumer allowance or acquire a standalone recheck claim.
    /// The returned guard retains the allowance through publication.
    pub fn verify_current(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        admission: Option<Arc<ResourceReservation>>,
        fence: &Fence<'_>,
    ) -> Result<ExtractionValidation<'_>> {
        let admission = match admission {
            Some(admission) => admission,
            None => self
                .resources
                .reserve("recheck", self.verification_request(), fence)?
                .into(),
        };
        fence.poll()?;
        let snapshot = admission.snapshot();
        let resident = self._metadata.snapshot();
        let request = self.verification_request();
        if admission.pool_root() != self.resources.pool().root()
            || snapshot.owner.project_root != resident.owner.project_root
            || snapshot.owner.run_accession != resident.owner.run_accession
            || snapshot.owner.run_accession.as_deref() != Some(&run.run_accession)
        {
            return Err(Condition::InvalidInput
                .with_message("extraction recheck requires its admitted pool, project and run"));
        }
        if snapshot.requested.cpu_threads < request.cpu_threads
            || snapshot.requested.memory_bytes < request.memory_bytes
        {
            return Err(Condition::ResourceRefused
                .with_message("extraction recheck requires more admitted CPU or memory"));
        }
        let db = &db.with_inspection_limits(self.limits)?;
        self.verify_catalog(db, run, config)?;
        let paths = ProjectPaths::new(db.path().parent().context("project has no root")?);
        let tool_changed = match &self.tool {
            Some(tool) => !tool_current(&XsraOptions::from_config(&config.extract)?, tool, fence)?,
            None => false,
        };
        if db
            .load_inspection_config(&paths.config_path, fence)?
            .extract
            .executable
            != self.executable
            || tool_changed
            || !db.verify_generation_head_checked(&self.download, fence)?
            || !db.verify_generation_head_checked(&self.extract, fence)?
        {
            return Err(Condition::InputChanged
                .with_message("current extraction source failed verification"));
        }
        if let Some(binding) = &self.binding {
            db.verify_input_binding(binding, fence)?;
        }
        Ok(ExtractionValidation {
            source: self,
            _admission: admission,
        })
    }
}

/// Retain the decoded inspection allowance through the final catalog transaction.
#[must_use = "retain extraction validation through publication"]
pub struct ExtractionValidation<'a> {
    source: &'a ExtractionSource,
    _admission: std::sync::Arc<ResourceReservation>,
}
impl ExtractionValidation<'_> {
    pub fn database(&self, db: &Database) -> Result<Database> {
        db.with_inspection_limits(self.source.limits)
    }
    pub fn verify_catalog(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<()> {
        self.source.verify_catalog(&self.database(db)?, run, config)
    }
}
