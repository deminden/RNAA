//! Reversible cleanup of exclusively project-owned, count-backed input files.
mod files;
mod io;
mod proof;
mod restore;
mod shared;
#[cfg(test)]
mod tests;
use super::{CleanupReport, OutputGroup, Seal, canonical_missing_path, quant_manifest_digest};
use crate::{
    ArtifactKind, ArtifactRecord, CleanupMode, CleanupWhen, Database, LibraryLayout,
    ManifestArtifact, ProjectConfig,
    error::Condition,
    util::{now_ms, sha256_hex as digest, trash_deadline_ms, write_json_pretty},
};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};
pub(super) fn fastq(kind: ArtifactKind) -> bool {
    kind.is_raw_fastq() || kind.is_trimmed_fastq()
}
fn selected(mode: CleanupMode, kind: ArtifactKind) -> bool {
    match mode {
        CleanupMode::None => false,
        CleanupMode::Fastq => fastq(kind),
        CleanupMode::Sra => kind == ArtifactKind::Sra,
        CleanupMode::All => fastq(kind) || kind == ArtifactKind::Sra,
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CleanupPolicy {
    pub mode: CleanupMode,
    pub when: CleanupWhen,
    pub trash_days: u64,
}
impl CleanupPolicy {
    pub fn from_config(config: &ProjectConfig) -> Self {
        Self {
            mode: config.quant.cleanup,
            when: config.quant.cleanup_on,
            trash_days: config.quant.trash_days,
        }
    }
}
#[derive(Clone)]
pub struct FileCleanupOptions {
    pub mode: CleanupMode,
    pub run: Option<String>,
    pub apply: bool,
    pub purge_expired: bool,
    pub trash_days: u64,
    pub expected_policy: Option<CleanupPolicy>,
}
#[derive(Debug, Serialize)]
pub struct FileCleanupEntry {
    pub trash_id: Option<String>,
    pub operation_id: Option<String>,
    pub run: String,
    pub path: String,
    pub state: String,
    pub action: String,
    pub bytes: u64,
    pub reason: Option<String>,
}
pub type FileCleanupReport = CleanupReport<FileCleanupEntry>;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Descriptor {
    schema_version: u32,
    trash_id: String,
    operation_id: String,
    project_id: String,
    run: String,
    layout: LibraryLayout,
    source_selection: String,
    record: ArtifactRecord,
    source: ManifestArtifact,
    canonical_source: String,
    producer: Option<String>,
    producer_seal: Option<String>,
    consumer: String,
    consumer_seal: String,
    consumer_manifest: String,
    binding: Option<String>,
    binding_sha256: Option<String>,
    mode: CleanupMode,
    created_at_ms: i64,
    purge_after_ms: i64,
}
pub(super) struct GenerationLink {
    pub(super) producer: Option<String>,
    pub(super) consumer: String,
    pub(super) restorable: bool,
    pub(super) absence: bool,
}
#[derive(Clone)]
pub(super) struct Stored {
    pub descriptor: Descriptor,
    pub state: String,
}
impl Stored {
    pub fn active_absence(&self) -> bool {
        matches!(
            self.state.as_str(),
            "MOVING" | "TRASHED" | "PURGING" | "PURGED"
        )
    }
}
impl Descriptor {
    fn entry(&self, state: &str, action: &str) -> FileCleanupEntry {
        FileCleanupEntry {
            trash_id: Some(self.trash_id.clone()),
            operation_id: Some(self.operation_id.clone()),
            run: self.run.clone(),
            path: self.record.path.clone(),
            state: state.into(),
            action: action.into(),
            bytes: self.source.bytes,
            reason: None,
        }
    }
}

impl Database {
    /// Finish only previously authorized moves; no new cleanup or expiration.
    /// Returns false when live readers prevent recovering a pending operation.
    pub fn recover_input_cleanup(&self) -> Result<bool> {
        let pending: bool = self.read_row("SELECT EXISTS(SELECT 1 FROM file_trash WHERE project_id=?1 AND state IN ('MOVING','RESTORING','PURGING'))", [self.project_id()], |row| row.get(0))?;
        if !pending {
            return Ok(true);
        }
        let Some((_lock, db)) = super::pins::maintenance_database(self)? else {
            return Ok(false);
        };
        db.recover_file_trash()?;
        Ok(true)
    }
    pub(super) fn file_trash_rows(&self) -> Result<Vec<Stored>> {
        self.file_trash_rows_filtered(None, None)
    }
    fn file_trash_rows_filtered(
        &self,
        run: Option<&str>,
        source: Option<&str>,
    ) -> Result<Vec<Stored>> {
        let run_filter = if run.is_some() {
            "run_accession=?2"
        } else {
            "?2 IS NULL"
        };
        let source_filter = if source.is_some() {
            "canonical_source=?3"
        } else {
            "?3 IS NULL"
        };
        let sql = format!(
            "SELECT trash_id,run_accession,canonical_source,operation_id,state,descriptor_json,descriptor_sha256,created_at_ms,purge_after_ms FROM file_trash WHERE project_id=?1 AND {run_filter} AND {source_filter} ORDER BY created_at_ms,trash_id"
        );
        let rows: Vec<Stored> =
            self.read_cached_rows(&sql, params![self.project_id(), run, source], |row| {
                let json = self.inspection_str(row, 5)?;
                let descriptor: Descriptor = serde_json::from_str(json)?;
                if serde_json::to_string(&descriptor)? != json
                    || digest(json.as_bytes()) != self.inspection_str(row, 6)?
                    || descriptor.trash_id != self.inspection_str(row, 0)?
                    || descriptor.run != self.inspection_str(row, 1)?
                    || descriptor.canonical_source != self.inspection_str(row, 2)?
                    || descriptor.operation_id != self.inspection_str(row, 3)?
                    || descriptor.created_at_ms != row.get::<_, i64>(7)?
                    || descriptor.purge_after_ms != row.get::<_, i64>(8)?
                {
                    return Err(Condition::InputChanged
                        .with_message("file trash catalog differs from its immutable descriptor"));
                }
                Ok(Stored {
                    descriptor,
                    state: row.get(4)?,
                })
            })?;
        for Stored { descriptor, .. } in &rows {
            self.verify_file_trash_receipt(descriptor)?;
        }
        Ok(rows)
    }

    fn verify_file_trash_receipt(&self, descriptor: &Descriptor) -> Result<()> {
        self.verify_trash_descriptor(descriptor)?;
        let witness = self.file_receipt_path(&descriptor.trash_id, false)?;
        let bytes = self.read_inspection_document(
            &witness,
            "file retention receipt",
            &self.ownership_fence(None),
        )?;
        if serde_json::to_value(descriptor)? != serde_json::from_slice::<serde_json::Value>(&bytes)?
        {
            return Err(Condition::InputChanged.with_message("file trash receipt witness changed"));
        }
        Ok(())
    }
    pub fn file_trash_status(&self) -> Result<serde_json::Value> {
        let _pin = super::pins::read_lock(self.path())?;
        let entries=self.file_trash_rows()?.into_iter().map(|row| {
            serde_json::json!({"trash_id":row.descriptor.trash_id,"operation_id":row.descriptor.operation_id,
                "run":row.descriptor.run,"kind":row.descriptor.record.kind,"source":row.descriptor.canonical_source,
                "state":row.state,"bytes":row.descriptor.source.bytes,"producer_generation":row.descriptor.producer,
                "consumer_generation":row.descriptor.consumer,"created_at_ms":row.descriptor.created_at_ms,"purge_after_ms":row.descriptor.purge_after_ms})
        }).collect::<Vec<_>>();
        Ok(serde_json::json!({"schema_version":1,"entries":entries}))
    }
    fn verify_cleanup_policy(&self, expected: Option<&CleanupPolicy>) -> Result<()> {
        if let Some(expected) = expected {
            let catalog: ProjectConfig = self.catalog_config()?;
            let disk = ProjectConfig::load(
                &self
                    .path()
                    .parent()
                    .context("project has no root")?
                    .join("rnaa.toml"),
            )?;
            let baseline = self.config_file_baseline().map(CleanupPolicy::from_config);
            if CleanupPolicy::from_config(&catalog) != *expected
                || &CleanupPolicy::from_config(&disk) != baseline.as_ref().unwrap_or(expected)
            {
                return Err(Condition::InputChanged
                    .with_message("cleanup policy changed during file cleanup; retry"));
            }
        }
        Ok(())
    }
    pub fn cleanup_files(&self, options: FileCleanupOptions) -> Result<FileCleanupReport> {
        let mut report = FileCleanupReport::new(options.apply, None);
        let Some((_lock, db)) = report.lock(self, options.trash_days)? else {
            return Ok(report);
        };
        let prior = options.apply.then(|| db.recover_file_trash()).transpose()?;
        db.verify_cleanup_policy(options.expected_policy.as_ref())?;
        let prior = match prior {
            Some(rows) => rows,
            None => db.file_trash_rows()?,
        };
        let prepared = db.plan_file_trash(&options, &mut report)?;
        let expired = plan_file_purge(prior, &options, &mut report.entries)?;
        if options.apply {
            db.apply_file_cleanup(&options, &prepared, &expired, &mut report.entries)?;
        }
        Ok(report)
    }

    fn plan_file_trash(
        &self,
        options: &FileCleanupOptions,
        report: &mut FileCleanupReport,
    ) -> Result<Vec<Descriptor>> {
        if options.mode == CleanupMode::None {
            return Ok(Vec::new());
        }
        let artifacts = self.list_artifacts()?;
        let mut multiplicity = BTreeMap::<String, usize>::new();
        for artifact in &artifacts {
            let path = canonical_missing_path(Path::new(&artifact.path))?
                .display()
                .to_string();
            *multiplicity.entry(path).or_default() += 1;
        }
        let mut operations = BTreeMap::new();
        let mut prepared = Vec::new();
        for artifact in artifacts {
            let Some(run) = artifact.run_accession.clone() else {
                continue;
            };
            if !selected(options.mode, artifact.kind)
                || options.run.as_ref().is_some_and(|wanted| *wanted != run)
            {
                continue;
            }
            let operation = operations
                .entry(run.clone())
                .or_insert_with(|| uuid::Uuid::new_v4().to_string());
            match self.prepare_trash_descriptor(
                &artifact,
                operation,
                options.mode,
                options.trash_days,
                &multiplicity,
            ) {
                Ok(descriptor) => {
                    report.entries.push(descriptor.entry("LIVE", "trash"));
                    prepared.push(descriptor);
                }
                Err(error) => {
                    report.errors.push(format!("{}: {error:#}", artifact.path));
                    report.entries.push(FileCleanupEntry {
                        trash_id: None,
                        operation_id: None,
                        run,
                        path: artifact.path,
                        state: "LIVE".into(),
                        action: "held".into(),
                        bytes: artifact.bytes,
                        reason: Some(format!("{error:#}")),
                    });
                }
            }
        }
        // An operation is a complete run group; one rejected member holds all.
        let incomplete = self.incomplete_cleanup_groups(&prepared)?;
        report.errors.extend(
            incomplete
                .iter()
                .map(|(run, reason)| format!("{run}: {reason}")),
        );
        for entry in &mut report.entries {
            if let Some(reason) = incomplete.get(&entry.run) {
                entry.action = "held".into();
                entry.reason = Some(reason.clone());
            }
        }
        let held = report
            .entries
            .iter()
            .filter(|entry| entry.action == "held")
            .map(|entry| entry.run.clone())
            .collect::<std::collections::BTreeSet<_>>();
        prepared.retain(|descriptor| !held.contains(&descriptor.run));
        for entry in &mut report.entries {
            if entry.action == "trash" && held.contains(&entry.run) {
                entry.action = "held_run_group".into();
            }
        }
        Ok(prepared)
    }

    fn apply_file_cleanup(
        &self,
        options: &FileCleanupOptions,
        prepared: &[Descriptor],
        expired: &[Stored],
        entries: &mut [FileCleanupEntry],
    ) -> Result<()> {
        self.verify_cleanup_policy(options.expected_policy.as_ref())?;
        if !prepared.is_empty() {
            self.mark_file_trash(prepared)?;
            for value in prepared {
                self.verify_file_trash_receipt(value)?;
            }
            for value in prepared {
                self.finish_file_transition(value, "MOVING")?;
            }
        }
        if !expired.is_empty() {
            self.verify_cleanup_policy(options.expected_policy.as_ref())?;
            self.mark_file_transition(expired.iter(), false)?;
            for row in expired {
                self.finish_file_transition(&row.descriptor, "PURGING")?;
            }
        }
        for entry in entries {
            match entry.action.as_str() {
                "trash" => entry.state = "TRASHED".into(),
                "purge" => entry.state = "PURGED".into(),
                _ => {}
            }
        }
        Ok(())
    }
}

fn plan_file_purge(
    prior: Vec<Stored>,
    options: &FileCleanupOptions,
    entries: &mut Vec<FileCleanupEntry>,
) -> Result<Vec<Stored>> {
    let timestamp = now_ms()?;
    let unexpired_groups = prior
        .iter()
        .filter(|row| row.state != "TRASHED" || row.descriptor.purge_after_ms > timestamp)
        .map(|row| row.descriptor.operation_id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    let mut expired = Vec::new();
    for row in prior {
        let purge = options.purge_expired
            && row.state == "TRASHED"
            && !unexpired_groups.contains(&row.descriptor.operation_id)
            && options
                .run
                .as_ref()
                .is_none_or(|run| *run == row.descriptor.run);
        entries.push(
            row.descriptor
                .entry(&row.state, if purge { "purge" } else { "retained" }),
        );
        if purge {
            expired.push(row);
        }
    }
    Ok(expired)
}
