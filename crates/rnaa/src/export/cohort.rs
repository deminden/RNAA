//! Cohort and admission checks for frozen outputs.
use super::{ObservedConfig, ProjectCtx};
use crate::quality;
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, Fence, ProjectConfig,
    cohorts::CohortSnapshot,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
    references::{ReferenceScope, ReferenceSelection},
};

enum Evidence {
    Cohort(CohortSnapshot),
    Admission(Box<Admission>),
}

pub(super) struct Guard {
    evidence: Evidence,
    digest: String,
}

#[derive(serde::Serialize)]
pub(super) struct Proof<'a> {
    membership_sha256: &'a str,
    algorithm: &'static str,
    full_freshness: bool,
}

impl Guard {
    pub(super) fn capture(
        project: ProjectCtx<'_>,
        heads: &[GenerationHead],
        check_admission: bool,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let ProjectCtx { db, config, .. } = project;
        let evidence = if check_admission {
            Evidence::Admission(Box::new(Admission::capture(db, config, fence)?))
        } else {
            Evidence::Cohort(CohortSnapshot::capture(db)?.0)
        };
        let digest = evidence.cohort().digest()?;
        let guard = Self { evidence, digest };
        for head in heads {
            let request = db.scientific_request(&head.request_sha256)?.context(
                "selected generation lacks a verified scientific request; cannot check current cohort",
            )?;
            let membership = ("active_cohort", &guard.digest, "the current active cohort");
            let dependencies = guard
                .admission()
                .into_iter()
                .flat_map(Admission::dependencies);
            for (key, expected, description) in std::iter::once(membership).chain(dependencies) {
                if request.dependencies.get(key) != Some(expected) {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "selected {} generation does not match {description}",
                        head.output_group.as_str()
                    )));
                }
            }
        }
        guard.verify(db, &ObservedConfig::read(project, fence)?, Some(fence))?;
        Ok(guard)
    }

    pub(super) fn admission(&self) -> Option<&Admission> {
        match &self.evidence {
            Evidence::Cohort(_) => None,
            Evidence::Admission(guard) => Some(guard),
        }
    }

    pub(super) fn proof(&self) -> Proof<'_> {
        Proof {
            membership_sha256: &self.digest,
            algorithm: "active_cohort_v2",
            full_freshness: false,
        }
    }

    pub(super) fn verify(
        &self,
        db: &Database,
        config: &ObservedConfig<'_>,
        fence: Option<&Fence<'_>>,
    ) -> Result<()> {
        let snapshot = self.evidence.cohort();
        for observed in [config.effective, &config.catalog, &config.disk] {
            snapshot.verify_config(observed)?;
        }
        match self.admission() {
            Some(admission) => match fence {
                Some(fence) => admission.verify_current(db, config.effective, fence),
                None => admission.verify_catalog(db, config.effective),
            },
            None => snapshot.verify_catalog(db).map(|_| ()),
        }
    }
}

impl Evidence {
    fn cohort(&self) -> &CohortSnapshot {
        match self {
            Self::Cohort(snapshot) => snapshot,
            Self::Admission(guard) => guard.eligibility.cohort(),
        }
    }
}

pub(super) struct Admission {
    eligibility: quality::Snapshot,
    reference: ReferenceSelection,
    eligibility_digest: String,
    reference_digest: String,
}

#[derive(serde::Serialize)]
pub(super) struct AdmissionProof<'a> {
    eligibility_sha256: &'a str,
    reference_sha256: &'a str,
    full_freshness: bool,
}

impl Admission {
    pub(super) fn eligible(&self) -> &std::collections::BTreeSet<String> {
        &self.eligibility.eligible
    }
    pub(super) fn reference(&self) -> &ReferenceSelection {
        &self.reference
    }
    pub(super) fn verify_request<P: serde::Serialize>(
        &self,
        request: &mut rnaa_stages::analysis_request::AnalysisRequest<P>,
        db: &Database,
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.eligibility.bind(request)?;
        crate::reference::bind(request, &self.reference)?;
        request.verify_current_settings(db, fence)?;
        request.verify_inputs(fence)?;
        if request.request.digest()? != head.request_sha256 {
            let label = if head.output_group == OutputGroup::De {
                "DE"
            } else {
                "correlation"
            };
            return Err(Condition::InputChanged.with_message(format_args!(
                "selected {label} generation does not match the reconstructed current scientific request"
            )));
        }
        Ok(())
    }
    pub(super) fn capture(
        db: &Database,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let eligibility = quality::Snapshot::observe(db, config, fence)?;
        let eligibility_digest = eligibility.digest()?;
        let reference = db
            .selected_reference()?
            .context("no selected reference; cannot check current admission")?;
        let reference_digest = reference.fingerprint(ReferenceScope::Analysis)?;
        Ok(Self {
            eligibility,
            reference,
            eligibility_digest,
            reference_digest,
        })
    }

    pub(super) fn dependencies(&self) -> [(&'static str, &String, &'static str); 2] {
        [
            (
                "eligibility",
                &self.eligibility_digest,
                "current QC eligibility or quantified abundance inputs",
            ),
            (
                "reference",
                &self.reference_digest,
                "the current selected reference",
            ),
        ]
    }

    pub(super) fn verify_current(
        &self,
        db: &Database,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.eligibility.verify_current(db, config, fence)?;
        self.reference
            .verify_current(db, config, ReferenceScope::Analysis, fence)
    }

    pub(super) fn verify_catalog(&self, db: &Database, config: &ProjectConfig) -> Result<()> {
        self.eligibility.verify_catalog(db, config)?;
        self.reference
            .verify_catalog(db, config, ReferenceScope::Analysis)
    }

    pub(super) fn proof(&self) -> AdmissionProof<'_> {
        AdmissionProof {
            eligibility_sha256: &self.eligibility_digest,
            reference_sha256: &self.reference_digest,
            full_freshness: false,
        }
    }
}

#[cfg(all(test, any(target_os = "macos", target_os = "linux")))]
mod tests {
    use super::*;
    use rnaa_storage::jobs::{JobLease, JobOutcome};
    use rnaa_storage::{ProjectPaths, error::condition};
    use std::fs;

    #[test]
    fn changed_configuration_at_publication_preserves_staging() -> Result<()> {
        use std::io::Write;
        for change_disk in [true, false] {
            let root = tempfile::tempdir()?;
            let paths = ProjectPaths::new(root.path());
            let config = ProjectConfig::default();
            config.save(&paths.config_path)?;
            let db = Database::create(root.path(), &config)?;
            let plan = db
                .analysis_metadata_plan(true)?
                .with_config_file(&paths.config_path)?;
            let mut lease =
                JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
                    .context("missing export lease")?;
            let owned = lease.database().with_inspection_limits(plan.limits)?;
            let fence = &Fence::never();
            let guard =
                Guard::capture(ProjectCtx::new(&paths, &owned, &config), &[], false, fence)?;
            let staged = root.path().join("staged");
            let destination = root.path().join("published");
            fs::create_dir(&staged)?;
            fs::write(staged.join("result"), b"keep")?;
            if change_disk {
                fs::OpenOptions::new()
                    .append(true)
                    .open(&paths.config_path)?
                    .write_all(b"\n# grew after admission\n")?;
            } else {
                let mut changed = config.clone();
                changed.resolver.fields.push("changed".into());
                db.set_project_config(&changed)?;
            }
            let result = super::super::publication::publish(
                &owned,
                &staged,
                &destination,
                fence,
                |transaction| {
                    let observed =
                        ObservedConfig::read(ProjectCtx::new(&paths, transaction, &config), fence)?;
                    guard.verify(transaction, &observed, None)
                },
            );
            assert_eq!(
                condition(&result.unwrap_err()),
                Some(Condition::InputChanged)
            );
            assert!(!destination.exists());
            assert_eq!(fs::read(staged.join("result"))?, b"keep");
            lease.finish(JobOutcome::Failed, Some("configuration changed"))?;
        }
        Ok(())
    }
}
