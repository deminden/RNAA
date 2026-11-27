use super::*;
use std::collections::BTreeSet;

impl Database {
    pub(super) fn restore_registrations_allowed(&self, values: &[&Descriptor]) -> Result<bool> {
        let Some(first) = values.first() else {
            return Ok(true);
        };
        let run = self
            .get_run_for_ingest(&first.run)?
            .context("file restore run disappeared")?;
        let selection = digest(serde_json::to_vec(&run.remote_files)?);
        let mut producers = BTreeSet::new();
        for value in values {
            if value.run != first.run
                || selection != value.source_selection
                || run.library_layout != value.layout
                || canonical_missing_path(Path::new(&value.record.path))?
                    != Path::new(&value.canonical_source)
            {
                return Ok(false);
            }
            producers.extend(value.producer.as_deref());
        }
        for id in producers {
            let producer = self
                .committed_seal(id)?
                .context("file restore producer disappeared")?;
            if self
                .generation_head(producer.head.output_group, &first.run)?
                .is_none_or(|head| head.generation_id != id)
            {
                return Ok(false);
            }
        }
        let family = |kind: ArtifactKind| {
            (
                kind.is_raw_fastq(),
                kind.is_trimmed_fastq(),
                kind == ArtifactKind::Sra,
            )
        };
        for active in self.list_artifacts_for_run(Some(&first.run))? {
            if values
                .iter()
                .any(|value| family(active.kind) == family(value.record.kind))
                && !values
                    .iter()
                    .any(|expected| expected.record.path == active.path)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub fn restore_file_trash(&self, id: &str) -> Result<serde_json::Value> {
        let (_lock, db) = super::super::pins::maintenance_database(self)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("project inputs are in use; retry restore")
        })?;
        let rows = db.recover_file_trash()?;
        db.restore_file_operation(id, &rows)
    }
    fn restore_file_operation(&self, id: &str, rows: &[Stored]) -> Result<serde_json::Value> {
        let selected = rows
            .iter()
            .find(|row| row.descriptor.trash_id == id)
            .ok_or_else(|| Condition::InvalidInput.with_message("unknown file trash identity"))?;
        let operation = &selected.descriptor.operation_id;
        let group = rows
            .iter()
            .filter(|row| row.descriptor.operation_id == *operation)
            .collect::<Vec<_>>();
        let mut report = serde_json::json!({
            "operation_id": operation,
            "restored": group.iter().map(|row| &row.descriptor.trash_id).collect::<Vec<_>>(),
        });
        if group.iter().all(|row| row.state == "RESTORED") {
            report["already_restored"] = true.into();
            return Ok(report);
        }
        if selected.state != "TRASHED" {
            return Err(
                Condition::InvalidInput.with_message("only retained file trash can be restored")
            );
        }
        if group.iter().any(|row| row.state != "TRASHED") {
            return Err(Condition::InputChanged
                .with_message("the complete cleanup operation is no longer restorable"));
        }
        self.mark_file_transition(group.iter().copied(), true)?;
        let values = group.iter().map(|row| &row.descriptor).collect::<Vec<_>>();
        self.finish_file_restore(&values)?;
        Ok(report)
    }
    fn restorable_file<'a>(
        &self,
        mode: CleanupMode,
        rows: impl Iterator<Item = &'a Stored>,
    ) -> Result<Option<&'a str>> {
        let mut groups = BTreeMap::<&str, Vec<&Stored>>::new();
        for row in rows {
            groups
                .entry(&row.descriptor.operation_id)
                .or_default()
                .push(row);
        }
        let mut result = None;
        for group in groups.into_values() {
            if !group
                .iter()
                .any(|row| selected(mode, row.descriptor.record.kind))
                || group
                    .iter()
                    .any(|row| !matches!(row.state.as_str(), "MOVING" | "TRASHED"))
            {
                continue;
            }
            let values = group.iter().map(|row| &row.descriptor).collect::<Vec<_>>();
            if !self.restore_registrations_allowed(&values)? {
                continue;
            }
            let mut valid = true;
            for value in &values {
                let paths = [
                    self.verified_trash_path(&value.trash_id, false)?,
                    self.original_file_path(value, false)?,
                ];
                let mut existing = paths.iter().filter(|path| path.exists()).peekable();
                if existing.peek().is_none()
                    || existing.any(|path| self.verify_trash_file(path, value).is_err())
                {
                    valid = false;
                    break;
                }
            }
            if valid && result.is_none() {
                result = Some(values[0].trash_id.as_str());
            }
        }
        Ok(result)
    }
    pub fn can_restore_run_inputs(&self, run: &str, mode: CleanupMode) -> Result<bool> {
        let _pin = if self.generation_maintenance {
            None
        } else {
            Some(super::super::pins::read_lock(self.path())?)
        };
        let rows = self.file_trash_rows_filtered(Some(run), None)?;
        Ok(self.restorable_file(mode, rows.iter())?.is_some())
    }
    pub fn restore_run_inputs(&self, run: &str, mode: CleanupMode) -> Result<bool> {
        let (_lock, db) = super::super::pins::maintenance_database(self)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("project inputs are in use; retry recovery")
        })?;
        let rows = db.recover_file_trash()?;
        if let Some(id) =
            db.restorable_file(mode, rows.iter().filter(|row| row.descriptor.run == run))?
        {
            db.restore_file_operation(id, &rows)?;
            return Ok(true);
        }
        Ok(false)
    }
}
