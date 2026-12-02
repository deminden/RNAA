//! Reversible generation retirement. A project-wide exclusive lock excludes live
//! workers, path snapshots and database mutations throughout planning and moves.
mod files;
mod graph;
mod unpublished;
pub use unpublished::{UnpublishedCleanupEntry, UnpublishedCleanupReport};
#[cfg(test)]
mod tests;
use super::{CleanupReport, GenerationGcOptions, Seal, lineage::seal_digest};
use crate::{
    ArtifactRecord, Database, ManifestArtifact,
    error::Condition,
    util::{Sha256, file_checksum, now_ms, now_rfc3339, sha256_hex as digest, trash_deadline_ms},
};
use anyhow::{Context, Result, bail};
use graph::Graph;
use rusqlite::params;
use serde::Serialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
};

#[derive(Serialize)]
pub struct GenerationGcEntry {
    pub generation_id: String,
    pub group: String,
    pub subject: String,
    pub state: String,
    pub action: String,
    pub reasons: Vec<String>,
    pub payload_bytes: Option<u64>,
}
pub type GenerationGcReport = CleanupReport<GenerationGcEntry>;

pub(super) struct Retirement {
    id: String,
    state: String,
    inventory_sha256: String,
    artifacts_sha256: String,
    payload_inventory_json: String,
    seal_sha256: String,
    operation_id: String,
    trashed_at_ms: i64,
    purge_after_ms: i64,
}
impl Retirement {
    fn all(db: &Database) -> Result<BTreeMap<String, Self>> {
        db.read_cached_rows(
            "SELECT generation_id,state,inventory_sha256,artifacts_sha256,payload_inventory_json,
                    seal_sha256,operation_id,trashed_at_ms,purge_after_ms
             FROM generation_retirements WHERE project_id=?1",
            [db.project_id()],
            |row| {
                let id = db.inspection_text(row, 0)?;
                Ok((
                    id.clone(),
                    Self {
                        id,
                        state: row.get(1)?,
                        inventory_sha256: row.get(2)?,
                        artifacts_sha256: row.get(3)?,
                        payload_inventory_json: db.inspection_text(row, 4)?,
                        seal_sha256: row.get(5)?,
                        operation_id: row.get(6)?,
                        trashed_at_ms: row.get(7)?,
                        purge_after_ms: row.get(8)?,
                    },
                ))
            },
        )
    }
    fn verify_catalog(&self, graph: &Graph) -> Result<()> {
        let seal = graph
            .nodes
            .get(&self.id)
            .context("retirement has no committed generation")?;
        if self.inventory_sha256 != seal_digest(seal)?
            || graph.registry_digests.get(&self.id) != Some(&self.artifacts_sha256)
            || self.purge_after_ms < self.trashed_at_ms
            || uuid::Uuid::parse_str(&self.operation_id).is_err()
        {
            bail!(
                "generation retirement receipt differs from its catalog: {}",
                self.id
            );
        }
        let observed: Vec<ManifestArtifact> = serde_json::from_str(&self.payload_inventory_json)?;
        if !observed.is_sorted_by(|left, right| left.path < right.path) {
            bail!("retired generation inventory is out of order or contains duplicates");
        }
        // Pruned files are absent from the receipt, so it is a subset of the seal.
        if observed
            .iter()
            .any(|file| super::inventory::file_by_path(&seal.files, &file.path) != Some(file))
        {
            bail!("retirement contains unsealed payloads");
        }
        Ok(())
    }
}

impl Database {
    pub fn generation_storage_status(&self) -> Result<serde_json::Value> {
        let keeps=self.read(|conn| {
            let mut query=conn.prepare("SELECT generation_id,label,created_at FROM generation_keeps ORDER BY generation_id")?;
            Ok(query.query_map([],|row|Ok(serde_json::json!({"generation_id":row.get::<_,String>(0)?,"label":row.get::<_,String>(1)?,"created_at":row.get::<_,String>(2)?})))?.collect::<std::result::Result<Vec<_>,_>>()?)
        })?;
        let retired: Vec<_> = self.read_cached_rows(
            "SELECT generation_id,state,trashed_at_ms,purge_after_ms,operation_id
             FROM generation_retirements WHERE project_id=?1 ORDER BY generation_id",
            [self.project_id()],
            |row| Ok(serde_json::json!({
                "generation_id": self.inspection_str(row, 0)?, "state": self.inspection_str(row, 1)?,
                "trashed_at_ms": row.get::<_, i64>(2)?, "purge_after_ms": row.get::<_, i64>(3)?,
                "operation_id": self.inspection_str(row, 4)?,
            })),
        )?;
        let busy = super::pins::maintenance_lock_path(self.path())?.is_none();
        Ok(serde_json::json!({
            "schema_version": 2,
            "busy": busy,
            "keeps": keeps,
            "retirements": retired,
        }))
    }
    pub fn generation_keep(&self, id: &str, label: Option<&str>) -> Result<()> {
        self.atomic(|db| {
            if db.committed_seal(id)?.is_none() {return Err(Condition::InvalidInput.with_message("generation is not committed"));}
            if let Some(label)=label {
                if db.generation_retired(id)? {return Err(Condition::InvalidInput.with_message("restore the generation before keeping it"));}
                db.write(|conn| {conn.execute("INSERT INTO generation_keeps(generation_id,label,created_at) VALUES (?1,?2,?3) ON CONFLICT(generation_id) DO UPDATE SET label=excluded.label",params![id,label,now_rfc3339()])?;Ok(())})
            } else {db.write(|conn| {conn.execute("DELETE FROM generation_keeps WHERE generation_id=?1",[id])?;Ok(())})}
        })
    }
    pub(crate) fn generation_retired(&self, id: &str) -> Result<bool> {
        self.read(|conn| Self::generation_retired_in(conn, id))
    }

    pub(crate) fn generation_retired_in(conn: &crate::db::Connection, id: &str) -> Result<bool> {
        Ok(conn
            .prepare_cached(
                "SELECT EXISTS(SELECT 1 FROM generation_retirements WHERE generation_id=?1)",
            )?
            .query_row([id], |row| row.get(0))?)
    }
    pub fn generation_gc(&self, options: GenerationGcOptions) -> Result<GenerationGcReport> {
        let mut report = GenerationGcReport::new(options.apply, None);
        let Some((_lock, db)) = report.lock(self, options.trash_days)? else {
            return Ok(report);
        };
        if options.apply {
            db.recover_retirements()?;
        }
        let graph = Graph::capture(&db, |_| Ok(()))?;
        let mut reachable = graph.closure(graph.roots.keys().cloned());
        let mut observed = BTreeMap::new();
        let mut invalid = BTreeSet::new();
        // A damaged result stays in place and also keeps its proof dependencies.
        for id in graph.nodes.keys() {
            if !reachable.contains(id) && !graph.retired.contains_key(id) {
                match db.observe_live_generation(&graph, id) {
                    Ok(files) => {
                        observed.insert(id.clone(), files);
                    }
                    Err(error) => {
                        invalid.insert(id.clone());
                        report.errors.push(format!("{id}: {error:#}"));
                        reachable.extend(graph.closure([id.clone()]));
                    }
                }
            }
        }
        let purge_candidates = graph.expired_unprotected_trash(now_ms()?);
        let mut trash = Vec::new();
        let mut purge = Vec::new();
        for (id, seal) in &graph.nodes {
            let retired = graph.retired.get(id);
            let mut entry = GenerationGcEntry {
                generation_id: id.clone(),
                group: seal.head.output_group.as_str().into(),
                subject: seal.head.subject.clone(),
                state: retired.map_or("LIVE", |row| row.state.as_str()).into(),
                action: String::new(),
                reasons: graph.roots.get(id).into_iter().flatten().cloned().collect(),
                payload_bytes: observed
                    .get(id)
                    .map(|(files, _)| files.iter().map(|file| file.bytes).sum()),
            };
            if let Some(row) = retired {
                entry.action = if row.state == "PURGED" {
                    "already_purged"
                } else if row.state != "TRASHED" {
                    "resume_pending"
                } else if options.purge_expired && purge_candidates.contains(id) {
                    purge.push(row);
                    "purge"
                } else {
                    "held_trash_window_or_dependency"
                }
                .into();
            } else if invalid.contains(id) {
                entry.action = "held_invalid".into();
            } else if reachable.contains(id) {
                entry.action = "held_reachable".into();
                if entry.reasons.is_empty() {
                    entry.reasons.push("dependency_or_retention_proof".into());
                }
            } else if observed.contains_key(id) {
                entry.action = "trash".into();
                trash.push(id.clone());
            } else {
                entry.action = "held_invalid".into();
            }
            report.entries.push(entry);
        }
        if options.apply {
            for row in db.mark_generation_trash(&graph, &trash, &observed, options.trash_days)? {
                db.finish_generation_trash(&graph, &row)?;
            }
            // Only trash present at the beginning of this operation can be purged.
            db.mark_generation_transition(&graph, &purge, "PURGING")?;
            for row in purge {
                db.finish_generation_purge(&graph, row)?;
            }
            for entry in &mut report.entries {
                match entry.action.as_str() {
                    "trash" => entry.state = "TRASHED".into(),
                    "purge" => entry.state = "PURGED".into(),
                    _ => {}
                }
            }
        }
        Ok(report)
    }
    pub fn generation_restore(&self, id: &str) -> Result<()> {
        let (_lock, db) = super::pins::maintenance_database(self)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("generation store is busy; retry restore")
        })?;
        db.recover_retirements()?;
        let graph = Graph::capture(&db, |_| Ok(()))?;
        if !graph.nodes.contains_key(id) {
            return Err(Condition::InvalidInput.with_message("unknown committed generation"));
        }
        let needed = graph.closure([id.into()]);
        let mut restoring = Vec::new();
        for id in needed {
            if let Some(row) = graph.retired.get(&id) {
                if row.state != "TRASHED" {
                    return Err(Condition::InvalidInput.with_message(format_args!(
                        "generation or required dependency has already been purged: {id}"
                    )));
                }
                restoring.push(row);
            }
        }
        if let Some(operation) = db.mark_generation_transition(&graph, &restoring, "RESTORING")? {
            db.finish_generation_restore(&graph, &restoring, &operation)?;
        }
        Ok(())
    }
}
