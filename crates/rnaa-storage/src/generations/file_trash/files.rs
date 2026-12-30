use super::*;
use crate::filesystem::recover_remove;
use std::collections::BTreeSet;

impl Database {
    pub(super) fn mark_file_trash(&self, values: &[Descriptor]) -> Result<()> {
        for value in values {
            self.verify_trash_file(&self.original_file_path(value, false)?, value)?;
            if self.copy_staging_path(value, false)?.exists() {
                bail!("cleanup copy staging identity already exists");
            }
            let path = self.file_receipt_path(&value.trash_id, true)?;
            if path.exists() {
                bail!("file cleanup receipt identity already exists");
            }
            write_json_pretty(&path, value)?;
        }
        self.atomic(|db| {
            let mut checked = BTreeSet::new();
            for value in values {
                let current = db
                    .registered_run_artifact(&value.run, &value.record.path)?
                    .context("cleanup registration disappeared")?;
                if current != value.record {
                    return Err(Condition::InputChanged.with_message(
                        "cleanup input registration changed before publication",
                    ));
                }
                if checked.insert((&value.run, &value.consumer, value.binding.as_deref()))
                    && db.selected_generation(OutputGroup::Quant, &value.run)?.is_none_or(|current| {
                        current.head().generation_id != value.consumer
                            || value.binding.as_ref().is_some_and(|id| {
                                current.binding().map(|binding| &binding.binding_id) != Some(id)
                            })
                    })
                {
                    return Err(Condition::InputChanged.with_message(
                        "cleanup count or input binding changed before publication",
                    ));
                }
                let json=serde_json::to_string(value)?;
                db.write(|conn| {
                    conn.execute("INSERT INTO file_trash(trash_id,project_id,run_accession,canonical_source,operation_id,state,descriptor_json,descriptor_sha256,created_at_ms,purge_after_ms) VALUES (?1,?2,?3,?4,?5,'MOVING',?6,?7,?8,?9)",
                        params![value.trash_id,db.project_id(),value.run,value.canonical_source,value.operation_id,json,digest(json.as_bytes()),value.created_at_ms,value.purge_after_ms])?;
                    Ok(())
                })?;
                db.delete_artifact(&value.record.path)?;
                db.append_event("cleanup",Some(&value.run),"input file trash marked",serde_json::json!({"trash_id":value.trash_id,"operation_id":value.operation_id,"source":value.canonical_source,"consumer_generation":value.consumer,"purge_after_ms":value.purge_after_ms}))?;
            }
            Ok(())
        })
    }
    pub(super) fn mark_file_transition<'a>(
        &self,
        rows: impl Iterator<Item = &'a Stored> + Clone,
        restore: bool,
    ) -> Result<()> {
        let next = if restore { "RESTORING" } else { "PURGING" };
        self.verify_file_trash_receipts(rows.clone().map(|row| &row.descriptor))?;
        for row in rows.clone() {
            let value = &row.descriptor;
            if restore && self.copy_staging_path(value, true)?.try_exists()? {
                return Err(Condition::InputChanged
                    .with_message("restore copy staging identity already exists"));
            }
            self.verify_trash_file(
                &self.verified_trash_path(&value.trash_id, false, false)?,
                value,
            )?;
        }
        self.atomic(|db| {
            for row in rows {
                db.transition_file_trash(&row.descriptor.trash_id, "TRASHED", next)?;
            }
            Ok(())
        })
    }
    pub(super) fn transition_file_trash(&self, id: &str, from: &str, to: &str) -> Result<()> {
        self.write(|conn| {
            if conn.execute(
                "UPDATE file_trash SET state=?1 WHERE trash_id=?2 AND state=?3",
                params![to, id, from],
            )? != 1
            {
                return Err(Condition::InputChanged.with_message("file trash state changed"));
            }
            Ok(())
        })
    }
    pub(super) fn recover_file_trash(&self, scope: ReceiptScope<'_>) -> Result<Vec<Stored>> {
        let mut rows = self.file_trash_rows(scope)?;
        let mut restoring = BTreeMap::<&str, Vec<_>>::new();
        for Stored {
            descriptor: value,
            state,
        } in &mut rows
        {
            let next = match state.as_str() {
                "MOVING" | "PURGING" => self.finish_file_transition(value, state)?,
                "RESTORING" => {
                    restoring
                        .entry(&value.operation_id)
                        .or_default()
                        .push((&*value, state));
                    continue;
                }
                "TRASHED" | "RESTORED" | "PURGED" => continue,
                _ => bail!("unsupported file trash transition"),
            };
            *state = next.into();
        }
        for group in restoring.into_values() {
            self.finish_file_restore(group.iter().map(|(value, _)| *value))?;
            for (_, state) in group {
                *state = "RESTORED".into();
            }
        }
        Ok(rows)
    }

    pub(super) fn finish_file_transition(
        &self,
        value: &Descriptor,
        state: &str,
    ) -> Result<&'static str> {
        let next = match state {
            "MOVING" => {
                self.move_cleanup_file(value, false)?;
                "TRASHED"
            }
            "PURGING" => {
                recover_remove(
                    &self.verified_trash_path(&value.trash_id, false, false)?,
                    |path| self.verify_trash_file(path, value),
                    |path| fs::remove_file(path),
                )?;
                "PURGED"
            }
            _ => bail!("unsupported file trash transition"),
        };
        self.transition_file_trash(&value.trash_id, state, next)?;
        Ok(next)
    }

    pub(super) fn finish_file_restore<'a>(
        &self,
        values: impl Iterator<Item = &'a Descriptor> + Clone,
    ) -> Result<()> {
        for value in values.clone() {
            self.move_cleanup_file(value, true)?;
        }
        let register = self.restore_registrations_allowed(values.clone())?;
        self.atomic(|db| {
            if register {db.record_artifacts(values.clone().map(|value| &value.record))?;}
            for value in values {
                db.transition_file_trash(&value.trash_id, "RESTORING", "RESTORED")?;
                db.append_event("cleanup",Some(&value.run),"input file restored",serde_json::json!({"trash_id":value.trash_id,"operation_id":value.operation_id,"registered":register}))?;
            }
            Ok(())
        })
    }
}
