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

#[derive(Clone, Copy)]
enum ReceiptScope<'a> {
    All,
    Run(&'a str),
    Source(&'a str),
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
        db.recover_file_trash(ReceiptScope::All)?;
        Ok(true)
    }
    fn file_trash_rows(&self, scope: ReceiptScope<'_>) -> Result<Vec<Stored>> {
        let (filter, key) = match scope {
            ReceiptScope::All => ("?2 IS NULL", None),
            ReceiptScope::Run(run) => ("run_accession=?2", Some(run)),
            ReceiptScope::Source(path) => ("canonical_source=?2", Some(path)),
        };
        let sql = format!(
            "SELECT trash_id,run_accession,canonical_source,operation_id,state,descriptor_json,descriptor_sha256,created_at_ms,purge_after_ms FROM file_trash WHERE project_id=?1 AND {filter} ORDER BY created_at_ms,trash_id"
        );
        let rows: Vec<Stored> =
            self.read_cached_rows(&sql, params![self.project_id(), key], |row| {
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
        self.verify_file_trash_receipts(rows.iter().map(|row| &row.descriptor))?;
        Ok(rows)
    }

    fn verify_file_trash_receipts<'a>(
        &self,
        values: impl Iterator<Item = &'a Descriptor> + Clone,
    ) -> Result<()> {
        self.verify_trash_catalog(values.clone())?;
        let checks = self.ownership_fence(None);
        for descriptor in values {
            let witness = self.file_receipt_path(&descriptor.trash_id, false)?;
            let bytes =
                self.read_inspection_document(&witness, "file retention receipt", &checks)?;
            if serde_json::to_value(descriptor)?
                != serde_json::from_slice::<serde_json::Value>(&bytes)?
            {
                return Err(
                    Condition::InputChanged.with_message("file trash receipt witness changed")
                );
            }
        }
        Ok(())
    }
    pub fn file_trash_status(&self) -> Result<serde_json::Value> {
        let _pin = super::pins::read_lock(self.path())?;
        let entries=self.file_trash_rows(ReceiptScope::All)?.into_iter().map(|row| {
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
        db.clean_locked(&options, ReceiptScope::All, &mut report)?;
        Ok(report)
    }

    /// The same for `options.run` alone, while jobs of other runs go on.
    ///
    /// Jobs read files of their own run only, so that it is enough that no job has this
    /// one and that no other cleanup changes the records.
    pub fn cleanup_idle_run(&self, options: &FileCleanupOptions) -> Result<FileCleanupReport> {
        let run = options.run.as_deref().context("a cleanup of one run")?;
        let mut report = FileCleanupReport::new(options.apply, None);
        let done = match super::pins::cleaner_lock(self.path())? {
            None => None,
            Some(_lock) => self.with_idle_run(run, |db| {
                db.clean_locked(options, ReceiptScope::Run(run), &mut report)
            })?,
        };
        report.busy = done.is_none();
        Ok(report)
    }

    /// The caller keeps others from the files and records in `scope`.
    fn clean_locked(
        &self,
        options: &FileCleanupOptions,
        scope: ReceiptScope<'_>,
        report: &mut FileCleanupReport,
    ) -> Result<()> {
        let prior = options
            .apply
            .then(|| self.recover_file_trash(scope))
            .transpose()?;
        self.verify_cleanup_policy(options.expected_policy.as_ref())?;
        let prior = match prior {
            Some(rows) => rows,
            None => self.file_trash_rows(scope)?,
        };
        let prepared = self.plan_file_trash(options, report)?;
        let expired = plan_file_purge(prior, options, &mut report.entries)?;
        if options.apply {
            self.apply_file_cleanup(options, &prepared, &expired, &mut report.entries)?;
        }
        Ok(())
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
            self.verify_file_trash_receipts(prepared.iter())?;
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
