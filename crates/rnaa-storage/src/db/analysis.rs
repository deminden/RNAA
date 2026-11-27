//! Analysis stage state and contrast catalog access.
use super::{Connection, Database, parse_catalog_enum};
use crate::jobs::JobStage;
use crate::model::{ContrastSpec, ProjectStageRecord};
use crate::state::ProjectStageState;
use crate::util::now_rfc3339;
use anyhow::{Context, Result};
use rusqlite::{Row, params};

/// Which analysis stages should return to pending after an input changes.
#[derive(Clone, Copy)]
pub enum AnalysisInvalidation {
    /// Reset only registered analysis stages.
    Existing,
    /// Reset registered stages that were done.
    Completed,
    /// Reset all analysis stages, creating pending rows if needed.
    All,
}

impl Database {
    /// Returns whether any analysis stage rows were affected.
    pub fn invalidate_analysis(&self, scope: AnalysisInvalidation, reason: &str) -> Result<bool> {
        self.write(|conn| self.invalidate_analysis_tx(conn, scope, reason))
    }

    pub(crate) fn invalidate_analysis_tx(
        &self,
        conn: &Connection,
        scope: AnalysisInvalidation,
        reason: &str,
    ) -> Result<bool> {
        let mut update = conn.prepare_cached(
            "WITH targets(stage) AS (VALUES (?6), (?7), (?8))
             INSERT INTO project_stages (project_id, stage, state, last_error, updated_at)
             SELECT ?1, targets.stage, 'PENDING', ?2, ?3 FROM targets
             LEFT JOIN project_stages AS current
                 ON current.project_id = ?1 AND current.stage = targets.stage
             WHERE ?4 OR (current.state IS NOT NULL AND (NOT ?5 OR current.state = 'DONE'))
             ON CONFLICT(project_id, stage) DO UPDATE SET
                state = excluded.state, last_error = excluded.last_error,
                updated_at = excluded.updated_at",
        )?;
        Ok(update.execute(params![
            self.project_id(),
            reason,
            now_rfc3339(),
            matches!(scope, AnalysisInvalidation::All),
            matches!(scope, AnalysisInvalidation::Completed),
            JobStage::Normalize.as_str(),
            JobStage::Deseq2.as_str(),
            JobStage::Corr.as_str(),
        ])? != 0)
    }

    pub fn replace_contrasts(&self, contrasts: &[ContrastSpec]) -> Result<()> {
        ContrastSpec::validate_all(contrasts, &self.job_fence())?;
        self.write(|conn| {
            conn.execute(
                "DELETE FROM contrasts WHERE project_id = ?1",
                params![self.project_id],
            )?;
            for contrast in contrasts {
                conn.execute(
                    "INSERT INTO contrasts (project_id, name, factor, level_a, level_b) VALUES (?1, ?2, ?3, ?4, ?5)",
                    params![
                        self.project_id,
                        contrast.name,
                        contrast.factor,
                        contrast.level_a,
                        contrast.level_b
                    ],
                )?;
            }
            Ok(())
        })
    }

    pub fn list_contrasts(&self) -> Result<Vec<ContrastSpec>> {
        self.read_cached_rows(
            "SELECT name, factor, level_a, level_b FROM contrasts WHERE project_id = ?1 ORDER BY name",
            [self.project_id()],
            |row| {
                Ok(ContrastSpec {
                    name: row.get(0)?,
                    factor: row.get(1)?,
                    level_a: row.get(2)?,
                    level_b: row.get(3)?,
                })
            },
        )
    }

    pub fn set_project_stage_state(
        &self,
        stage: &str,
        state: ProjectStageState,
        last_error: Option<&str>,
    ) -> Result<()> {
        self.write(|conn| {
            conn.execute(
                "INSERT INTO project_stages (project_id, stage, state, last_error, updated_at)
                 VALUES (?1, ?2, ?3, ?4, ?5)
                 ON CONFLICT(project_id, stage) DO UPDATE SET
                   state = excluded.state,
                   last_error = excluded.last_error,
                   updated_at = excluded.updated_at",
                params![
                    self.project_id,
                    stage,
                    state.as_str(),
                    last_error,
                    now_rfc3339()
                ],
            )
            .with_context(|| format!("failed to set project stage state for {stage}"))?;
            Ok(())
        })
    }

    pub fn list_project_stage_states(&self) -> Result<Vec<ProjectStageRecord>> {
        self.read_cached_rows(
            "SELECT project_id, stage, state, last_error, updated_at FROM project_stages WHERE project_id = ?1 ORDER BY stage",
            [self.project_id()],
            |row| Ok(parse_project_stage(row)?),
        )
    }
}

fn parse_project_stage(row: &Row<'_>) -> rusqlite::Result<ProjectStageRecord> {
    let state = parse_catalog_enum(2, &row.get::<_, String>(2)?)?;
    Ok(ProjectStageRecord {
        project_id: row.get(0)?,
        stage: row.get(1)?,
        state,
        last_error: row.get(3)?,
        updated_at: row.get(4)?,
    })
}
