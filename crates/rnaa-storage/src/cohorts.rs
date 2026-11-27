//! Durable selection and biological identity, separate from retained run history.
use crate::error::Condition;
use crate::fingerprint::StageRequest;
use crate::util::now_rfc3339;
use crate::{Database, InputType, LibraryLayout, MetadataMergeStrategy, RunRecord};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

macro_rules! run_sample_identity {
    ($columns:literal, $filter:literal) => {
        concat!(
            "SELECT ",
            $columns,
            " FROM runs r LEFT JOIN run_metadata m
            ON m.project_id=r.project_id AND m.run_accession=r.run_accession
            AND m.field_name='biological_sample_id' WHERE r.project_id=?1",
            $filter
        )
    };
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SelectorContract {
    inputs: Vec<(String, InputType)>,
    overrides: Vec<(i64, String, MetadataMergeStrategy)>,
    resolver: crate::ResolverConfig,
}
impl SelectorContract {
    fn validate_cohort(&self, cohort: Option<&ActiveCohort>) -> Result<()> {
        if let Some(cohort) = cohort {
            if &cohort.selectors != self {
                return Err(Condition::InputChanged.with_message(
                    "cohort selectors changed; run `rnaa resolve` before processing",
                ));
            }
        } else if !self.inputs.is_empty() || !self.overrides.is_empty() {
            return Err(Condition::InvalidInput.with_message(
                "cohort has not been resolved; run `rnaa resolve` before processing",
            ));
        }
        Ok(())
    }

    pub fn verify_config(&self, config: &crate::ProjectConfig) -> Result<()> {
        if self.resolver != config.resolver {
            return Err(Condition::InputChanged
                .with_message("resolver configuration changed; resolve the cohort again"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IdentitySource {
    Declared,
    SampleAccession,
    RunFallback,
}
impl IdentitySource {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Declared => "declared",
            Self::SampleAccession => "sample_accession",
            Self::RunFallback => "run_fallback",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BiologicalSample {
    pub id: String,
    pub source: IdentitySource,
}
impl BiologicalSample {
    pub fn for_run(run: &RunRecord) -> Result<Self> {
        Self::from_fields(
            &run.run_accession,
            run.sample_accession.as_deref(),
            run.metadata.get("biological_sample_id").map(String::as_str),
        )
    }

    fn from_fields(run: &str, sample: Option<&str>, declared: Option<&str>) -> Result<Self> {
        if let Some(id) = declared {
            if id.trim().is_empty() {
                bail!("empty biological_sample_id for {run}");
            }
            return Ok(Self {
                id: id.trim().into(),
                source: IdentitySource::Declared,
            });
        }
        if let Some(id) = sample.map(str::trim).filter(|id| !id.is_empty()) {
            return Ok(Self {
                id: id.to_ascii_uppercase(),
                source: IdentitySource::SampleAccession,
            });
        }
        Ok(Self {
            id: run.into(),
            source: IdentitySource::RunFallback,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CohortMember {
    pub run: String,
    pub sample: BiologicalSample,
}

impl CohortMember {
    fn verify_sample(&self, sample: BiologicalSample) -> Result<()> {
        if sample != self.sample {
            return Err(Condition::InputChanged.with_message(format_args!(
                "biological identity changed for {}; resolve the cohort again",
                self.run
            )));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ActiveCohort {
    schema_version: u32,
    pub cohort_id: String,
    project_id: String,
    selectors: SelectorContract,
    pub members: Vec<CohortMember>,
}

/// Exact catalog projection used by an analysis. Progress and timestamps are
/// deliberately excluded; metadata and sample identity remain scientific inputs.
#[derive(Debug, Clone, PartialEq, Eq)]
struct MemberMetadata {
    member: CohortMember,
    study: String,
    experiment: Option<String>,
    sample_accession: Option<String>,
    layout: LibraryLayout,
    platform: Option<String>,
    instrument: Option<String>,
    remote_files: Vec<crate::RemoteFile>,
    metadata: BTreeMap<String, String>,
}
impl MemberMetadata {
    fn from_run(run: &RunRecord) -> Result<Self> {
        Ok(Self {
            member: CohortMember {
                run: run.run_accession.clone(),
                sample: BiologicalSample::for_run(run)?,
            },
            study: run.study_accession.clone(),
            experiment: run.experiment_accession.clone(),
            sample_accession: run.sample_accession.clone(),
            layout: run.library_layout,
            platform: run.instrument_platform.clone(),
            instrument: run.instrument_model.clone(),
            remote_files: run.remote_files.clone(),
            metadata: run.metadata.clone(),
        })
    }
}

#[derive(Debug, Clone)]
pub struct CohortSnapshot {
    head: Option<String>,
    selectors: SelectorContract,
    members: Vec<MemberMetadata>,
}

struct Membership<'a>(&'a [MemberMetadata]);

impl Serialize for Membership<'_> {
    fn serialize<S: serde::Serializer>(
        &self,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        use serde::ser::SerializeSeq;
        let mut sequence = serializer.serialize_seq(Some(self.0.len()))?;
        for row in self.0 {
            sequence.serialize_element(&row.member)?;
        }
        sequence.end()
    }
}

impl CohortSnapshot {
    pub(crate) fn explicit_run_accessions(&self) -> Option<impl Iterator<Item = &str>> {
        self.head
            .as_ref()
            .map(|_| self.members.iter().map(|row| row.member.run.as_str()))
    }

    /// Bound the scientific membership projection without cloning raw metadata.
    pub fn identity_encoded_bytes(&self, fence: &crate::Fence<'_>) -> Result<u64> {
        crate::util::json_size_checked(&Membership(&self.members), fence)
    }

    /// Freeze the cohort and its run records from one catalog snapshot.
    pub fn capture(db: &Database) -> Result<(Self, Vec<RunRecord>)> {
        db.read_snapshot(|db| {
            let selectors = db.selector_contract()?;
            let cohort = db.active_cohort()?;
            let runs =
                db.active_runs_for(&selectors, cohort.as_ref(), crate::db::RunMetadata::All)?;
            let members = runs
                .iter()
                .map(MemberMetadata::from_run)
                .collect::<Result<_>>()?;
            Ok((
                Self {
                    head: cohort.map(|cohort| cohort.cohort_id),
                    selectors,
                    members,
                },
                runs,
            ))
        })
    }
    pub fn digest(&self) -> Result<String> {
        // Membership determines scientific admission. Full source metadata,
        // selectors and the concrete head remain transient publication guards.
        StageRequest::new("active_cohort", 2, Membership(&self.members)).digest()
    }
    /// Verify the frozen metadata and return the run records used for the check.
    pub fn verify_catalog(&self, db: &Database) -> Result<Vec<RunRecord>> {
        let runs = match self.explicit_run_accessions() {
            Some(accessions) => db.selected_runs(accessions)?,
            None => db.list_runs()?,
        };
        let cohort = db.active_cohort()?;
        let changed = || {
            Condition::InputChanged.with_message(
                "active cohort or biological sample metadata changed during analysis; retry analysis",
            )
        };
        if self.head.as_deref() != cohort.as_ref().map(|row| row.cohort_id.as_str())
            || self.selectors != db.selector_contract()?
            || cohort.as_ref().is_some_and(|cohort| {
                self.selectors != cohort.selectors
                    || self
                        .members
                        .iter()
                        .map(|row| &row.member)
                        .ne(cohort.members.iter())
            })
            || self.members.len() != runs.len()
        {
            return Err(changed());
        }
        for (member, run) in self.members.iter().zip(&runs) {
            if *member != MemberMetadata::from_run(run)? {
                return Err(changed());
            }
        }
        Ok(runs)
    }
    pub fn verify_config(&self, config: &crate::ProjectConfig) -> Result<()> {
        self.selectors.verify_config(config)
    }
}

impl Database {
    /// Matrix columns may refer to inactive runs or their biological identities.
    pub fn run_sample_identities(&self) -> Result<Vec<(String, BiologicalSample)>> {
        self.read_cached_rows(
            run_sample_identity!(
                "r.run_accession, r.sample_accession, m.field_value",
                " ORDER BY r.run_accession"
            ),
            [self.project_id()],
            |row| {
                let run: String = row.get(0)?;
                let sample = BiologicalSample::from_fields(
                    &run,
                    row.get_ref(1)?.as_str_or_null()?,
                    row.get_ref(2)?.as_str_or_null()?,
                )?;
                Ok((run, sample))
            },
        )
    }

    pub(crate) fn run_sample_identity_bytes(&self) -> Result<u64> {
        let bytes: i64 = self.read_row(
            run_sample_identity!(
                "COALESCE(SUM(128 + octet_length(r.run_accession)
                + COALESCE(octet_length(r.sample_accession),0)
                + COALESCE(octet_length(m.field_value),0)),0)",
                ""
            ),
            [self.project_id()],
            |row| row.get(0),
        )?;
        bytes.try_into().context("invalid run identity estimate")
    }

    pub fn selector_contract(&self) -> Result<SelectorContract> {
        self.read(|conn| {
            let mut budget = self.inspection_budget();
            let mut stmt = conn.prepare_cached("SELECT input_id, input_type FROM inputs WHERE project_id = ?1 ORDER BY input_id, input_type")?;
            let inputs = budget.query_collect(&mut stmt, [self.project_id()], |row| {
                Ok((row.get(0)?, row.get_ref(1)?.as_str()?.parse()?))
            })?;
            let mut stmt = conn.prepare_cached("SELECT id, stored_path, merge_strategy FROM metadata_overrides WHERE project_id = ?1 ORDER BY id")?;
            let overrides = budget.query_collect(&mut stmt, [self.project_id()], |row| {
                Ok((row.get(0)?, row.get(1)?, serde_json::from_str(row.get_ref(2)?.as_str()?)?))
            })?;
            let config: crate::ProjectConfig = conn.query_optional_cached(
                "SELECT config_json FROM projects WHERE project_id = ?1", [self.project_id()], |row| {
                    budget.charge(row)?;
                    Ok(serde_json::from_str(self.inspection_str(row, 0)?)?)
                })?.context("project configuration is missing")?;
            Ok(SelectorContract { inputs, overrides, resolver: config.resolver })
        })
    }

    pub fn verify_cohort_config(&self, config: &crate::ProjectConfig) -> Result<()> {
        if let Some(cohort) = self.active_cohort()?
            && cohort.selectors.resolver != config.resolver
        {
            return Err(Condition::InputChanged.with_message(
                "resolver configuration changed; run `rnaa resolve` before processing",
            ));
        }
        Ok(())
    }

    pub fn active_cohort(&self) -> Result<Option<ActiveCohort>> {
        self.read_optional(
            "SELECT c.cohort_id, c.project_id, c.descriptor_json FROM cohort_heads h JOIN cohorts c ON c.cohort_id = h.cohort_id WHERE h.project_id = ?1",
            [self.project_id()], |row| {
                let id = row.get_ref(0)?.as_str()?;
                let project = row.get_ref(1)?.as_str()?;
                let descriptor: ActiveCohort = serde_json::from_str(self.inspection_str(row, 2)?)
                    .context("invalid active cohort descriptor")?;
                let ids = descriptor.members.iter().map(|member| &member.run).collect::<BTreeSet<_>>();
                if descriptor.schema_version != 1 || descriptor.cohort_id != id
                    || descriptor.project_id != project || project != self.project_id()
                    || ids.len() != descriptor.members.len()
                    || ids.iter().any(|id| id.trim().is_empty()) {
                    bail!("invalid active cohort identity or member list");
                }
                Ok(descriptor)
            },
        )
    }

    pub fn list_active_runs(&self) -> Result<Vec<RunRecord>> {
        self.read_active_runs(crate::db::RunMetadata::All)
    }

    /// Load progress and source fields with only the biological identity metadata.
    /// Use `list_active_runs` when the complete run metadata is needed.
    pub fn list_active_runs_for_progress(&self) -> Result<Vec<RunRecord>> {
        self.read_active_runs(crate::db::RunMetadata::SampleIdentity)
    }

    fn read_active_runs(&self, fields: crate::db::RunMetadata) -> Result<Vec<RunRecord>> {
        let selection = self.selector_contract()?;
        self.active_runs_for(&selection, self.active_cohort()?.as_ref(), fields)
    }

    /// Recheck a queued run against the current cohort without loading peer runs.
    pub fn run_is_active(&self, run: &str) -> Result<bool> {
        let selection = self.selector_contract()?;
        let cohort = self.active_cohort()?;
        selection.validate_cohort(cohort.as_ref())?;
        let Some(cohort) = cohort else {
            return Ok(self.run_state(run)?.is_some());
        };
        let Some(member) = cohort.members.iter().find(|member| member.run == run) else {
            return Ok(false);
        };
        let sample = self
            .read(|conn| {
                conn.query_optional_cached(
                    run_sample_identity!(
                        "r.sample_accession,m.field_value",
                        " AND r.run_accession=?2"
                    ),
                    params![self.project_id(), run],
                    |row| {
                        self.inspection_budget().charge(row)?;
                        BiologicalSample::from_fields(
                            run,
                            self.inspection_optional_str(row, 0)?,
                            self.inspection_optional_str(row, 1)?,
                        )
                    },
                )
            })?
            .with_context(|| format!("active cohort member {run} is missing"))?;
        member.verify_sample(sample)?;
        Ok(true)
    }

    fn active_runs_for(
        &self,
        selection: &SelectorContract,
        cohort: Option<&ActiveCohort>,
        fields: crate::db::RunMetadata,
    ) -> Result<Vec<RunRecord>> {
        selection.validate_cohort(cohort)?;
        let Some(cohort) = cohort else {
            // Existing projects and explicitly imported runs have no selectors.
            return self.read_run_list(None, fields);
        };
        let runs = self.read_selected_runs(
            cohort.members.iter().map(|member| member.run.as_str()),
            fields,
        )?;
        for (run, member) in runs.iter().zip(&cohort.members) {
            member.verify_sample(BiologicalSample::for_run(run)?)?;
        }
        Ok(runs)
    }

    pub fn publish_resolved_cohort(
        &self,
        runs: &[RunRecord],
        selectors: &SelectorContract,
        expected_head: Option<&str>,
        publish: impl FnOnce(&Database) -> Result<()>,
    ) -> Result<ActiveCohort> {
        let ids = runs
            .iter()
            .map(|run| &run.run_accession)
            .collect::<BTreeSet<_>>();
        if ids.len() != runs.len()
            || runs.iter().any(|run| {
                run.project_id != self.project_id() || run.run_accession.trim().is_empty()
            })
        {
            bail!("resolved cohort contains duplicate, empty or foreign run IDs");
        }
        let mut members = runs
            .iter()
            .map(|run| {
                Ok(CohortMember {
                    run: run.run_accession.clone(),
                    sample: BiologicalSample::for_run(run)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        members.sort_by(|a, b| a.run.cmp(&b.run));
        let cohort = ActiveCohort {
            schema_version: 1,
            cohort_id: uuid::Uuid::new_v4().to_string(),
            project_id: self.project_id().into(),
            selectors: selectors.clone(),
            members,
        };
        self.atomic(|db| {
            if db.selector_contract()? != *selectors || db.active_cohort()?.as_ref().map(|cohort| cohort.cohort_id.as_str()) != expected_head {
                return Err(Condition::InputChanged.with_message(
                    "resolution was superseded or selectors changed; retry `rnaa resolve`",
                ));
            }
            db.upsert_runs(runs)?;
            db.write(|conn| {
                conn.execute("INSERT INTO cohorts (cohort_id, project_id, descriptor_json, created_at) VALUES (?1, ?2, ?3, ?4)", params![cohort.cohort_id, self.project_id(), serde_json::to_string(&cohort)?, now_rfc3339()])?;
                conn.execute("INSERT INTO cohort_heads (project_id, cohort_id) VALUES (?1, ?2) ON CONFLICT(project_id) DO UPDATE SET cohort_id = excluded.cohort_id", params![self.project_id(), cohort.cohort_id])?;
                db.invalidate_analysis_tx(conn, crate::AnalysisInvalidation::Existing, "active cohort was resolved again")?;
                Ok(())
            })?;
            db.append_event("resolve", None, "published active cohort", serde_json::json!({"cohort_id":cohort.cohort_id,"run_count":cohort.members.len()}))?;
            publish(db)?;
            Ok(())
        })?;
        Ok(cohort)
    }
}

#[cfg(test)]
mod tests;
