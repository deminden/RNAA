//! Current-source revalidation under standalone or combined consumer admission.
use super::*;

impl ExtractionSource {
    pub fn verify_current(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<ExtractionValidation<'_>> {
        let admission = self
            .resources
            .reserve("recheck", self.verification_request(), &|| db.check_job())?;
        self.verify_current_admitted(db, run, config, admission)
    }

    /// Additional capacity beyond the small resident source witness. Include
    /// this request in the consumer's complete atomic publication bundle.
    pub fn verification_request(&self) -> ResourceRequest {
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: self
                .inspection_memory
                .saturating_sub(self._metadata.snapshot().requested.memory_bytes),
            ..Default::default()
        }
    }

    /// Validate under a complete consumer allowance without another capacity
    /// wait. A consumer attempt may differ from the original observation attempt.
    /// The returned guard retains that allowance through publication.
    pub fn verify_current_admitted(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        admission: impl Into<std::sync::Arc<ResourceReservation>>,
    ) -> Result<ExtractionValidation<'_>> {
        let admission = admission.into();
        db.check_job()?;
        let snapshot = admission.snapshot();
        let resident = self._metadata.snapshot();
        let request = self.verification_request();
        if admission.pool_root() != self.resources.pool().root()
            || snapshot.owner.project_root != resident.owner.project_root
            || snapshot.owner.run_accession != resident.owner.run_accession
            || snapshot.owner.run_accession.as_deref() != Some(&run.run_accession)
            || snapshot.requested.cpu_threads < request.cpu_threads
            || snapshot.requested.memory_bytes < request.memory_bytes
        {
            bail!("extraction recheck requires its admitted pool, project, run and capacity");
        }
        let db = &db.with_inspection_limits(self.limits)?;
        self.verify_catalog(db, run, config)?;
        let paths = ProjectPaths::new(db.path().parent().context("project has no root")?);
        if db
            .load_inspection_config(&paths.config_path)?
            .extract
            .executable
            != self.executable
            || !tool_current(
                &XsraOptions::from_config(&config.extract)?,
                &self.tool,
                &|| db.check_job(),
            )?
            || !db.verify_generation_head(&self.download)?
            || !db.verify_generation_head(&self.extract)?
        {
            bail!("current extraction source failed verification");
        }
        if let Some(binding) = &self.binding {
            db.verify_input_binding(binding)?;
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
        self.source.verify_catalog(db, run, config)
    }
}
