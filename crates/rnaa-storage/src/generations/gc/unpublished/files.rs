use super::*;
use crate::filesystem::{recover_move, recover_remove, rename_durable};
use std::io::Write;
impl Database {
    pub(super) fn mark_unpublished(&self, plans: &[Descriptor]) -> Result<()> {
        if plans.is_empty() {
            return Ok(());
        }
        for plan in plans {
            let source = tree::container(self, &plan.generation.id, false, false)?;
            tree::verify(&source, &plan.tree, tree::Verification::Flush)
                .context("unpublished files changed before trash marking")?;
            let path = catalog::witness_path(self, &plan.operation_id, true)?;
            crate::util::publish_file(
                &path,
                |temporary| Ok(temporary.write_all(&serde_json::to_vec(plan)?)?),
                &crate::Fence::never(),
            )?;
        }
        self.atomic(|db| {
            let rows=GenerationRow::unpublished(db)?;
            for plan in plans {
                let mut expected=plan.generation.clone();expected.state=plan.original_state.clone();
                if rows.get(&expected.id)!=Some(&expected) {bail!("unpublished catalog changed before trash marking");}
                expected.verify_unpublished(db)?;
                let json=serde_json::to_string(plan)?;
                db.write(|conn| {
                    conn.execute("UPDATE artifact_generations SET state='ABANDONED' WHERE generation_id=?1",[&expected.id])?;
                    conn.execute("INSERT INTO unpublished_generation_trash(generation_id,project_id,state,descriptor_json,descriptor_sha256,trashed_at_ms,purge_after_ms) VALUES (?1,?2,'TRASHING',?3,?4,?5,?6)",params![expected.id,db.project_id(),json,digest(&json),plan.trashed_at_ms,plan.purge_after_ms])?;
                    Ok(())
                })?;
                db.append_event("cleanup",None,"unpublished generation trash marked",serde_json::json!({"generation_id":expected.id,"attempt_id":expected.attempt,"operation_id":plan.operation_id,"purge_after_ms":plan.purge_after_ms}))?;
            }
            Ok(())
        })
    }
    pub(super) fn recover_unpublished(
        &self,
        rows: &mut BTreeMap<String, Receipt>,
        errors: &mut Vec<String>,
    ) {
        // Restore first: moving a diagnostic container back may resolve aliases.
        // Then build one protected catalog view for the remaining moves/purges,
        // rather than rescanning the complete generation graph per candidate.
        rows.retain(|id, row| {
            if row.state != "RESTORING" {
                return true;
            }
            match self.recover_unpublished_row(row, None) {
                Ok(()) => false,
                Err(error) => {
                    errors.push(format!("{id} pending restore: {error:#}"));
                    true
                }
            }
        });
        let mut pending = rows
            .values_mut()
            .filter(|row| matches!(row.state.as_str(), "TRASHING" | "PURGING"))
            .peekable();
        if pending.peek().is_none() {
            return;
        }
        let protection = Protection::capture(self);
        for row in pending {
            let result = match &protection {
                Ok(protection) => self.recover_unpublished_row(row, Some(protection)),
                Err(error) => Err(anyhow::anyhow!("protection catalog: {error:#}")),
            };
            if let Err(error) = result {
                errors.push(format!(
                    "{} pending {}: {error:#}",
                    row.descriptor.generation.id, row.state
                ));
            }
        }
    }
    fn recover_unpublished_row(
        &self,
        row: &mut Receipt,
        protection: Option<&Protection>,
    ) -> Result<()> {
        let id = &row.descriptor.generation.id;
        let restore = row.state == "RESTORING";
        if !restore {
            let reasons = protection
                .context("unpublished recovery requires a protection snapshot")?
                .reasons(self, id)?;
            if !reasons.is_empty() {
                bail!(
                    "unpublished data acquired references: {}",
                    reasons.join(", ")
                );
            }
        }
        if row.state == "PURGING" {
            recover_remove(
                &tree::container(self, id, true, false)?,
                |path| tree::verify(path, &row.descriptor.tree, tree::Verification::Remaining),
                |path| fs::remove_dir_all(path),
            )?;
            row.transition(self, "PURGED")?;
        } else if matches!(row.state.as_str(), "TRASHING" | "RESTORING") {
            let source = tree::container(self, id, restore, false)?;
            let target = tree::container(self, id, !restore, true)?;
            recover_move(
                &source,
                &target,
                |path| tree::verify(path, &row.descriptor.tree, tree::Verification::Complete),
                rename_durable,
                "ambiguous unpublished cleanup/restore paths",
            )?;
            if restore {
                self.atomic(|db| {
                    db.write(|conn| {
                        if conn.execute("DELETE FROM unpublished_generation_trash WHERE generation_id=?1 AND state='RESTORING'", [id])? != 1 {
                            bail!("unpublished trash state changed");
                        }
                        Ok(())
                    })?;
                    db.append_event("cleanup",None,"unpublished diagnostic data restored without publishing a result",serde_json::json!({"generation_id":id}))
                })?;
            } else {
                row.transition(self, "TRASHED")?;
            }
        } else {
            bail!("unsupported unpublished cleanup state");
        }
        Ok(())
    }
}
