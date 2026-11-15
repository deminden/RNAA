//! Snapshot and revalidate the bounded journal before taking cleanup authority.
//! Unknown paths stay held; only recorded directory/file identities can move.
use super::*;
mod operations;
mod planning;
use operations::{observe, recover, verify_payload};
use planning::{Snapshot, known_root, snapshot, validate_work};
use std::fs;

#[derive(Debug, Clone)]
pub struct ScratchCleanupOptions {
    pub apply: bool,
    pub purge_expired: bool,
    pub trash_days: u64,
    pub restore: Option<String>,
}
#[derive(Debug, Serialize)]
pub struct ScratchEntry {
    pub operation_id: String,
    pub path: PathBuf,
    pub state: String,
    pub action: String,
    pub reason: Option<String>,
    pub bytes: Option<u64>,
}
#[derive(Serialize)]
pub struct ScratchReport<'a> {
    pub schema_version: u32,
    pub applied: bool,
    pub busy: bool,
    pub complete: bool,
    pub entries: Vec<ScratchEntry>,
    #[serde(skip)]
    _work: &'a ResourceReservation,
}

/// A scalar snapshot only. No decoded journal or filesystem authority crosses
/// the full-capacity wait; execution takes exclusion and hashes it again.
pub struct ScratchMaintenancePlan {
    project: PathBuf,
    project_identity: Identity,
    base: PathBuf,
    base_identity: Identity,
    snapshot: Snapshot,
}
impl ScratchMaintenancePlan {
    pub fn inspection_request(base: &Path) -> ResourceRequest {
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: MEMORY,
            disks: vec![DiskRequest {
                path: base.into(),
                bytes: JOURNAL_BYTES,
            }],
        }
    }
    pub fn capture(
        project: &Path,
        base: &Path,
        work: &ResourceReservation,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<Self>> {
        validate_work(work, &Self::inspection_request(base))?;
        let project = fs::canonicalize(project)?;
        if work.snapshot().owner.project_root != project {
            bail!("codec inspection belongs to another project");
        }
        let base = fs::canonicalize(base)?;
        let namespace = Namespace::load(&base)?;
        let _lock = match &namespace {
            Some(n) => match n.lock(true)? {
                Some(lock) => Some(lock),
                None => return Ok(None),
            },
            None => None,
        };
        let snapshot = snapshot(namespace.as_ref(), check)?;
        Ok(Some(Self {
            project_identity: Identity::capture(&project, true)?,
            project,
            base_identity: Identity::capture(&base, true)?,
            base,
            snapshot,
        }))
    }
    pub fn request(&self) -> Result<ResourceRequest> {
        let paths = (self.base.as_os_str().len() as u64)
            .checked_add(self.project.as_os_str().len() as u64)
            .and_then(|n| n.checked_mul(16))
            .and_then(|n| n.checked_add(4096))
            .context("codec report paths overflow")?;
        let memory = self
            .snapshot
            .bytes
            .checked_mul(64)
            .and_then(|n| n.checked_add(self.snapshot.entries.checked_mul(paths)?))
            .and_then(|n| n.checked_add(MEMORY))
            .context("codec journal memory overflow")?;
        let disk = self
            .snapshot
            .entries
            .checked_add(1)
            .and_then(|n| n.checked_mul(JOURNAL_BYTES))
            .context("codec cleanup journal allowance overflow")?;
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: memory,
            disks: vec![DiskRequest {
                path: self.base.clone(),
                bytes: disk,
            }],
        })
    }
    pub fn execute<'a>(
        &self,
        work: &'a ResourceReservation,
        options: ScratchCleanupOptions,
        check: &impl Fn() -> Result<()>,
    ) -> Result<ScratchReport<'a>> {
        validate_work(work, &self.request()?)?;
        if work.snapshot().owner.project_root != self.project
            || Identity::capture(&self.project, true)? != self.project_identity
            || Identity::capture(&self.base, true)? != self.base_identity
        {
            bail!("codec cleanup roots changed after admission");
        }
        if let Some(id) = &options.restore {
            uuid::Uuid::parse_str(id)?;
            if !options.apply {
                bail!("scratch restore requires apply");
            }
        }
        let mut report = ScratchReport {
            schema_version: 1,
            applied: options.apply,
            busy: false,
            complete: false,
            entries: vec![],
            _work: work,
        };
        let namespace = Namespace::load(&self.base)?;
        let _lock = match &namespace {
            Some(n) => match n.lock(true)? {
                Some(lock) => Some(lock),
                None => {
                    report.busy = true;
                    return Ok(report);
                }
            },
            None => None,
        };
        if snapshot(namespace.as_ref(), check)? != self.snapshot {
            bail!("codec scratch catalog changed during capacity admission; retry");
        }
        let Some(namespace) = namespace else {
            if options.restore.is_some() {
                bail!("scratch operation not found");
            }
            report.complete = true;
            return Ok(report);
        };
        let now = chrono::Utc::now().timestamp_millis();
        let deadline = options
            .trash_days
            .checked_mul(86_400_000)
            .and_then(|n| i64::try_from(n).ok())
            .and_then(|n| now.checked_add(n))
            .context("codec trash deadline overflow")?;
        let mut recorded = std::collections::BTreeSet::new();
        // Journal replacement changes directory iteration positions on some
        // filesystems. Freeze this bounded list before mutating any record, so a
        // newly trashed operation cannot be revisited and purged in this call.
        let mut journal_names = Vec::new();
        for entry in fs::read_dir(namespace.root.join("records"))? {
            check()?;
            if journal_names.len() as u64 >= self.snapshot.entries {
                bail!("codec journal grew beyond its admitted catalog");
            }
            journal_names.push(entry?.file_name());
        }
        journal_names.sort();
        for name in journal_names {
            check()?;
            let path = namespace.root.join("records").join(&name);
            let name = name.to_string_lossy().into_owned();
            let id = name
                .strip_suffix(".json")
                .filter(|id| uuid::Uuid::parse_str(id).is_ok());
            if let Some(wanted) = &options.restore
                && id != Some(wanted.as_str())
            {
                continue;
            }
            let mut item = ScratchEntry {
                operation_id: id.unwrap_or(&name).into(),
                path,
                state: "unknown".into(),
                action: "held".into(),
                reason: None,
                bytes: None,
            };
            let result = (|| -> Result<()> {
                let id = id.context("unindexed scratch journal; preserve it")?;
                recorded.insert(id.to_owned());
                let mut record = namespace.read(id)?;
                if record.project_root != self.project
                    || record.project_identity != self.project_identity
                {
                    bail!("scratch belongs to another project identity");
                }
                let was_trash = record.state == State::Trashed;
                item.state = state(&record.state);
                item.bytes = record.payload.as_ref().map(|p| p.bytes);
                if options.apply {
                    recover(&namespace, &mut record, check)?;
                }
                if options.restore.is_some() {
                    if record.state == State::Abandoned {
                        verify_payload(&namespace, &record, false, false, check)?;
                    } else {
                        if record.state != State::Trashed {
                            bail!("codec scratch is not restorable");
                        }
                        verify_payload(&namespace, &record, true, false, check)?;
                        record.state = State::Restoring;
                        namespace.write(&record)?;
                        recover(&namespace, &mut record, check)?;
                    }
                    item.action = "restored".into();
                } else {
                    match record.state {
                        State::Prepared => {
                            if io::present(&namespace.live(&record))?
                                || io::present(&namespace.location(&record, true))?
                            {
                                bail!("unrecorded scratch directory; preserve it");
                            }
                            item.action = "discard_empty_intent".into();
                            if options.apply {
                                record.state = State::Discarded;
                                namespace.write(&record)?;
                            }
                        }
                        State::Writing | State::Abandoned => {
                            let payload = observe(&namespace, &record, false, check)?;
                            item.bytes = payload.as_ref().map(|p| p.bytes);
                            item.action = "trash".into();
                            if options.apply {
                                record.payload = payload;
                                record.trashed_at_ms = Some(now);
                                record.purge_after_ms = Some(deadline);
                                record.state = State::Trashing;
                                namespace.write(&record)?;
                                recover(&namespace, &mut record, check)?;
                            }
                        }
                        State::Trashed => {
                            verify_payload(&namespace, &record, true, false, check)?;
                            if was_trash
                                && options.purge_expired
                                && record.purge_after_ms.context("trash deadline missing")? <= now
                            {
                                item.action = "purge".into();
                                if options.apply {
                                    record.state = State::Purging;
                                    namespace.write(&record)?;
                                    recover(&namespace, &mut record, check)?;
                                }
                            } else {
                                item.action = "held_trash_window".into();
                            }
                        }
                        State::Discarded | State::Purged => {
                            if io::present(&namespace.live(&record))?
                                || io::present(&namespace.location(&record, true))?
                            {
                                bail!("completed scratch has unexpected paths");
                            }
                            item.action = "already_removed".into();
                        }
                        _ => {
                            item.action = "resume_pending".into();
                        }
                    }
                }
                item.path = namespace.location(
                    &record,
                    matches!(
                        record.state,
                        State::Trashed | State::Trashing | State::Purging
                    ),
                );
                item.state = state(&record.state);
                Ok(())
            })();
            if let Err(error) = result {
                item.action = "held".into();
                item.reason = Some(format!("{error:#}"));
                if let Some(id) = id
                    && let Ok(fresh) = namespace.read(id)
                {
                    item.state = state(&fresh.state);
                }
            }
            report.entries.push(item);
        }
        if let Some(wanted) = &options.restore {
            if !recorded.contains(wanted) {
                bail!("scratch operation not found");
            }
        } else {
            for directory in ["", "live", "trash"] {
                for entry in fs::read_dir(namespace.root.join(directory))? {
                    check()?;
                    let entry = entry?;
                    if directory.is_empty() && known_root(&entry.file_name()) {
                        continue;
                    }
                    let id = entry.file_name().to_string_lossy().into_owned();
                    if directory.is_empty() || !recorded.contains(&id) {
                        if report.entries.len() as u64 >= self.snapshot.entries {
                            bail!("codec paths grew beyond the admitted report envelope");
                        }
                        report.entries.push(ScratchEntry {
                            operation_id: id,
                            path: entry.path(),
                            state: "unindexed".into(),
                            action: "held".into(),
                            reason: Some("no scratch ownership journal".into()),
                            bytes: None,
                        });
                    }
                }
            }
        }
        report
            .entries
            .sort_by(|a, b| a.operation_id.cmp(&b.operation_id));
        report.complete = report.entries.iter().all(|e| e.reason.is_none());
        Ok(report)
    }
}
fn state(state: &State) -> String {
    format!("{state:?}").to_lowercase()
}
