//! Reversible cleanup of tracked, terminal unpublished attempts; never result adoption.
mod catalog;
mod files;
mod protection;
#[cfg(test)]
mod tests;
mod tree;
use super::*;
use crate::generations::cleanup_paths::{self, DirectoryMode};
use catalog::{Descriptor, GenerationRow, Receipt};
use protection::Protection;
use serde::Deserialize;

#[derive(Serialize)]
pub struct UnpublishedCleanupEntry {
    pub generation_id: String,
    pub path: PathBuf,
    pub state: String,
    pub action: String,
    pub reasons: Vec<String>,
    pub logical_bytes: Option<u64>,
}
pub type UnpublishedCleanupReport = CleanupReport<UnpublishedCleanupEntry>;
#[derive(Default)]
struct CleanupPlan {
    trash: Vec<Descriptor>,
    purge: Vec<String>,
}

impl Database {
    pub fn unpublished_generation_status(&self) -> Result<serde_json::Value> {
        let _pin = super::super::pins::read_lock(self.path())?;
        let rows=Receipt::all(self)?.into_values().map(|row|serde_json::json!({"generation_id":row.descriptor.generation.id,"state":row.state,"operation_id":row.descriptor.operation_id,"trashed_at_ms":row.descriptor.trashed_at_ms,"purge_after_ms":row.descriptor.purge_after_ms})).collect::<Vec<_>>();
        Ok(serde_json::json!({"schema_version":1,"trash":rows}))
    }
    pub fn unpublished_generation_gc(
        &self,
        options: GenerationGcOptions,
    ) -> Result<UnpublishedCleanupReport> {
        let mut report = UnpublishedCleanupReport::new(options.apply, Some(1));
        let Some((_lock, db)) = report.lock(self, options.trash_days)? else {
            return Ok(report);
        };
        let mut receipts = Receipt::all(&db)?;
        if options.apply {
            db.recover_unpublished(&mut receipts, &mut report.errors);
        }
        let protection = match Protection::capture(&db) {
            Ok(value) => Some(value),
            Err(error) => {
                report.errors.push(format!("protection catalog: {error:#}"));
                None
            }
        };
        let plan =
            db.plan_unpublished_cleanup(&options, &receipts, protection.as_ref(), &mut report)?;
        db.report_unindexed(&mut report)?;
        if options.apply {
            // Purge candidates were selected before any new trash was marked.
            if !plan.trash.is_empty() {
                db.mark_unpublished(&plan.trash)?;
                receipts = Receipt::all(&db)?;
            }
            for id in plan.purge {
                receipts
                    .get_mut(&id)
                    .context("missing planned trash receipt")?
                    .transition(&db, "PURGING")?;
            }
            db.recover_unpublished(&mut receipts, &mut report.errors);
            for entry in &mut report.entries {
                if let Some(row) = receipts.get(&entry.generation_id) {
                    entry.state.clone_from(&row.state);
                }
            }
        }
        Ok(report)
    }

    fn plan_unpublished_cleanup(
        &self,
        options: &GenerationGcOptions,
        receipts: &BTreeMap<String, Receipt>,
        protection: Option<&Protection>,
        report: &mut UnpublishedCleanupReport,
    ) -> Result<CleanupPlan> {
        let generations = GenerationRow::unpublished(self)?;
        let mut plan = CleanupPlan::default();
        let now = now_ms()?;
        let deadline = trash_deadline_ms(now, options.trash_days)?;
        for row in generations.values() {
            let mut entry = UnpublishedCleanupEntry {
                generation_id: row.id.clone(),
                path: row.payload.clone(),
                state: row.state.clone(),
                action: String::new(),
                reasons: Vec::new(),
                logical_bytes: None,
            };
            let result = if let Some(receipt) = receipts.get(&row.id) {
                self.plan_receipt_purge(receipt, protection, now, options.purge_expired, &mut entry)
                    .map(|purge| {
                        if purge {
                            plan.purge.push(row.id.clone());
                        }
                    })
            } else {
                self.plan_unpublished_trash(row, protection, now, deadline, &mut entry)
                    .map(|descriptor| plan.trash.extend(descriptor))
            };
            if let Err(error) = result {
                entry.action = "held_invalid".into();
                entry.reasons.push(format!("{error:#}"));
                report.errors.push(format!("{}: {error:#}", row.id));
            }
            report.entries.push(entry);
        }
        Ok(plan)
    }

    fn plan_receipt_purge(
        &self,
        receipt: &Receipt,
        protection: Option<&Protection>,
        now: i64,
        may_purge: bool,
        entry: &mut UnpublishedCleanupEntry,
    ) -> Result<bool> {
        entry.state = receipt.state.clone();
        entry.logical_bytes = Some(receipt.descriptor.tree.iter().map(|item| item.bytes).sum());
        entry.action = match receipt.state.as_str() {
            "PURGED" => "already_purged",
            "TRASHED" => {
                let id = &receipt.descriptor.generation.id;
                entry.reasons = self.unpublished_protection_reasons(protection, id)?;
                if may_purge && receipt.descriptor.purge_after_ms <= now && entry.reasons.is_empty()
                {
                    tree::verify(
                        &tree::container(self, id, true, false)?,
                        &receipt.descriptor.tree,
                        tree::Verification::Complete,
                    )?;
                    entry.action = "purge".into();
                    return Ok(true);
                }
                "held_trash_window_or_reference"
            }
            _ => "resume_pending",
        }
        .into();
        Ok(false)
    }

    fn plan_unpublished_trash(
        &self,
        row: &GenerationRow,
        protection: Option<&Protection>,
        now: i64,
        deadline: i64,
        entry: &mut UnpublishedCleanupEntry,
    ) -> Result<Option<Descriptor>> {
        row.verify_unpublished(self)?;
        entry.reasons = self.unpublished_protection_reasons(protection, &row.id)?;
        if !entry.reasons.is_empty() {
            entry.action = "held_referenced".into();
            return Ok(None);
        }
        let source = tree::container(self, &row.id, false, false)?;
        if tree::container(self, &row.id, true, false)?.exists() {
            bail!("unpublished trash destination already exists");
        }
        let observed = tree::observe(&source)?;
        entry.logical_bytes = Some(observed.iter().map(|item| item.bytes).sum());
        let mut catalog = row.clone();
        catalog.state = "ABANDONED".into();
        entry.action = "trash".into();
        Ok(Some(Descriptor {
            schema_version: 1,
            operation_id: uuid::Uuid::new_v4().to_string(),
            generation: catalog,
            original_state: row.state.clone(),
            tree: observed,
            trashed_at_ms: now,
            purge_after_ms: deadline,
        }))
    }

    fn unpublished_protection_reasons(
        &self,
        protection: Option<&Protection>,
        id: &str,
    ) -> Result<Vec<String>> {
        let Some(protection) = protection else {
            return Ok(vec!["unverified_protection_catalog".into()]);
        };
        protection.reasons(self, id)
    }

    pub fn restore_unpublished_generation(&self, id: &str) -> Result<()> {
        let (_lock, db) = super::super::pins::maintenance_database(self)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("project is busy; retry unpublished restore")
        })?;
        let mut rows = Receipt::all(&db)?;
        let pending_restore = rows.get(id).is_some_and(|row| row.state == "RESTORING");
        let mut errors = Vec::new();
        db.recover_unpublished(&mut rows, &mut errors);
        if pending_restore && !rows.contains_key(id) {
            return Ok(());
        }
        let row = rows.get_mut(id).ok_or_else(|| {
            Condition::InvalidInput.with_message("no unpublished trash receipt for this generation")
        })?;
        if row.state != "TRASHED" {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "unpublished generation is not restorable: {}",
                row.state
            )));
        }
        tree::verify(
            &tree::container(&db, id, true, false)?,
            &row.descriptor.tree,
            tree::Verification::Complete,
        )?;
        row.transition(&db, "RESTORING")?;
        db.recover_unpublished(&mut rows, &mut errors);
        if rows.contains_key(id) {
            bail!("unpublished restore is pending: {}", errors.join("; "));
        }
        Ok(())
    }
    fn report_unindexed(&self, report: &mut UnpublishedCleanupReport) -> Result<()> {
        let root = cleanup_paths::directory(
            self,
            Path::new(".rnaa_generations"),
            DirectoryMode::AllowMissing,
        )?;
        if !root.exists() {
            return Ok(());
        }
        let indexed: BTreeSet<String> = self.read(|conn| {
            conn.query_collect(
                "SELECT generation_id FROM artifact_generations WHERE project_id=?1",
                [self.project_id()],
                |row| Ok(row.get(0)?),
            )
        })?;
        for entry in fs::read_dir(root)? {
            let entry = entry?;
            let id = entry.file_name().to_string_lossy().into_owned();
            if !indexed.contains(&id) {
                report.entries.push(UnpublishedCleanupEntry {
                    generation_id: id,
                    path: entry.path(),
                    state: "UNINDEXED".into(),
                    action: "held_unindexed".into(),
                    reasons: vec!["no_published_attempt_ownership_witness".into()],
                    logical_bytes: None,
                });
            }
        }
        report
            .entries
            .sort_by(|a, b| a.generation_id.cmp(&b.generation_id));
        Ok(())
    }
}
