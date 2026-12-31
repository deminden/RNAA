//! The history of a project.
use super::*;

impl Database {
    pub fn append_event(
        &self,
        stage: &str,
        run_accession: Option<&str>,
        message: &str,
        context: serde_json::Value,
    ) -> Result<()> {
        self.write(|conn| {
            conn.execute(
                "INSERT INTO events (project_id, ts, run_accession, stage, message, context_json) VALUES (?1, ?2, ?3, ?4, ?5, ?6)",
                params![
                    self.project_id,
                    now_rfc3339(),
                    run_accession,
                    stage,
                    message,
                    serde_json::to_string(&context)?
                ],
            )
            .with_context(|| format!("failed to append event for stage {stage}"))?;
            Ok(())
        })
    }

    pub fn list_events(&self, limit: usize) -> Result<Vec<EventRecord>> {
        self.read(|conn| {
            conn.query_collect(
                "SELECT id, project_id, ts, run_accession, stage, message, context_json
                 FROM events
                 ORDER BY id DESC
                 LIMIT ?1",
                params![limit as i64],
                |row| Ok(parse_event(row)?),
            )
        })
    }

    /// The context of the latest event of a run with this message.
    pub fn last_event_context(
        &self,
        run: &str,
        stage: &str,
        message: &str,
    ) -> Result<Option<serde_json::Value>> {
        let context: Option<String> = self.read_optional(
            "SELECT context_json FROM events
             WHERE run_accession = ?1 AND stage = ?2 AND message = ?3
             ORDER BY id DESC LIMIT 1",
            params![run, stage, message],
            |row| Ok(row.get(0)?),
        )?;
        Ok(context
            .map(|context| serde_json::from_str(&context))
            .transpose()?)
    }

    /// The accessions that gave no run when the project was last resolved.
    pub fn unresolved_inputs(&self) -> Result<Vec<crate::model::UnresolvedInput>> {
        self.of_last_resolution("unresolved")
    }

    /// What the last resolution warned about.
    pub fn resolution_warnings(&self) -> Result<Vec<String>> {
        self.of_last_resolution("warnings")
    }

    fn of_last_resolution<T: serde::de::DeserializeOwned>(&self, list: &str) -> Result<Vec<T>> {
        let context: Option<String> = self.read_optional(
            "SELECT context_json FROM events
             WHERE run_accession IS NULL AND stage = 'resolve' AND message = ?1
             ORDER BY id DESC LIMIT 1",
            [crate::model::ResolvedProject::EVENT],
            |row| Ok(row.get(0)?),
        )?;
        let Some(context) = context else {
            return Ok(Vec::new());
        };
        let mut context: serde_json::Value = serde_json::from_str(&context)?;
        match context.get_mut(list) {
            Some(list) => Ok(serde_json::from_value(list.take())?),
            None => Ok(Vec::new()),
        }
    }

    /// The context of the latest event with this message for each run that has one.
    pub fn last_event_contexts(
        &self,
        stage: &str,
        message: &str,
    ) -> Result<std::collections::BTreeMap<String, serde_json::Value>> {
        let rows: Vec<(String, serde_json::Value)> = self.read(|conn| {
            conn.query_collect(
                "SELECT run_accession, context_json FROM events
                 WHERE stage = ?1 AND message = ?2 AND run_accession IS NOT NULL
                 ORDER BY id",
                params![stage, message],
                |row| {
                    let context: String = row.get(1)?;
                    Ok((row.get(0)?, serde_json::from_str(&context)?))
                },
            )
        })?;
        Ok(rows.into_iter().collect())
    }

    /// What a run's recorded failure needs, from the event that recorded it.
    pub fn run_failure(&self, run: &str, error: &str) -> Result<crate::error::Failure> {
        use crate::error::{Condition, Failure};
        let context: Option<String> = self.read(|conn| {
            use rusqlite::OptionalExtension as _;
            Ok(conn
                .query_row(
                    "SELECT context_json FROM events
                     WHERE run_accession = ?1 AND json_extract(context_json, '$.error') = ?2
                     ORDER BY id DESC LIMIT 1",
                    params![run, error],
                    |row| row.get(0),
                )
                .optional()?)
        })?;
        #[derive(Default, serde::Deserialize)]
        struct Event {
            failure: Option<Failure>,
            error_condition: Option<Condition>,
        }
        let event = context
            .and_then(|context| serde_json::from_str::<Event>(&context).ok())
            .unwrap_or_default();
        Ok(event
            .failure
            .unwrap_or_else(|| Failure::from_condition(event.error_condition)))
    }

    pub fn last_errors(&self, limit: usize) -> Result<Vec<(String, String, String)>> {
        self.read(|conn| {
            conn.query_collect(
                "SELECT run_accession, state, last_error FROM runs WHERE last_error IS NOT NULL ORDER BY updated_at DESC LIMIT ?1",
                params![limit as i64],
                |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
            )
        })
    }
}
