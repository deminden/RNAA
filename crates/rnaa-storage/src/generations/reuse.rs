//! Historical lookup and fenced selection of an already committed payload.
use super::{GenerationHead, OutputGroup, Seal};
use crate::error::{Condition, tag};
use crate::{ArtifactRecord, Database, Fence, ManifestArtifact, jobs::JobOutcome};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use std::path::Path;

macro_rules! generation_history {
    ($rank:literal, $columns:literal, $joins:expr, $filter:literal) => {
        concat!("SELECT g.generation_id, g.committed_at, ", $rank, ", g.inventory_json", $columns,
            " FROM artifact_generations g ", $joins,
            " WHERE g.project_id=?1 AND g.output_group=?2 AND g.subject=?3 AND g.state='COMMITTED'
              AND NOT EXISTS (SELECT 1 FROM generation_retirements r WHERE r.generation_id=g.generation_id)",
            $filter)
    };
    ($columns:literal, $joins:literal, $filter:literal) => {
        generation_history!("(h.generation_id IS NOT NULL)", $columns,
            concat!("LEFT JOIN generation_heads h ON h.project_id=g.project_id AND h.output_group=g.output_group
                         AND h.subject=g.subject AND h.generation_id=g.generation_id ", $joins),
            $filter)
    };
}

const REUSE_CANDIDATE: &str = "SELECT g.inventory_json, g.artifacts_json, h.generation_id, selected.inventory_json
    FROM artifact_generations g
    LEFT JOIN generation_heads h ON h.project_id=g.project_id AND h.output_group=g.output_group AND h.subject=g.subject
    LEFT JOIN artifact_generations selected ON selected.generation_id=h.generation_id
        AND selected.generation_id<>g.generation_id AND selected.state='COMMITTED'
        AND selected.project_id=h.project_id AND selected.output_group=h.output_group AND selected.subject=h.subject
    WHERE g.project_id=?1 AND g.generation_id=?2 AND g.output_group=?3 AND g.subject=?4
    AND g.stage=?5 AND g.request_sha256=?6 AND g.state='COMMITTED'
    AND NOT EXISTS (SELECT 1 FROM generation_retirements r WHERE r.generation_id=g.generation_id)";

/// A producer's original inventory and its registry, matched against the seal.
pub struct ReuseCandidate<'a> {
    seal: &'a Seal,
    pub records: &'a [ArtifactRecord],
    pub is_selected: bool,
}

impl<'a> ReuseCandidate<'a> {
    pub fn file_witness(&self, path: &Path) -> Option<&'a ManifestArtifact> {
        self.seal.file_witness(path)
    }
}

/// Prepared outside the writer transaction. Callers must additionally validate the
/// stage's current scientific request and admission rules, just as for a fresh fit.
/// Private fields prevent constructing a token from unverified catalog metadata.
pub struct VerifiedGenerationReuse {
    _pin: std::sync::Arc<super::GenerationStorePin>,
    project_id: String,
    seal: Seal,
    records: Vec<ArtifactRecord>,
    records_json: String,
    expected_head: Option<GenerationHead>,
    pub(super) input_binding: Option<super::GenerationInputBinding>,
}

impl VerifiedGenerationReuse {
    pub(crate) fn shared_pin(&self) -> std::sync::Arc<super::GenerationStorePin> {
        self._pin.clone()
    }

    /// Bind a parser to a file inside this verified committed payload.
    pub fn file_witness(&self, path: &Path) -> Option<&ManifestArtifact> {
        self.seal.file_witness(path)
    }

    pub fn head(&self) -> &GenerationHead {
        &self.seal.head
    }

    pub fn artifacts(&self) -> &[ArtifactRecord] {
        &self.records
    }

    /// Bind shared-result provenance to the complete seal and original registry.
    pub(crate) fn evidence_sha256(&self, fence: &Fence<'_>) -> Result<String> {
        Ok(crate::util::json_compact_encoding_checked(
            &(&self.seal, &self.records_json),
            None,
            fence,
        )?
        .sha256)
    }

    pub fn artifact_count(&self) -> usize {
        self.records.len()
    }
}

impl Seal {
    fn file_witness(&self, path: &Path) -> Option<&ManifestArtifact> {
        if let Some(file) = path
            .to_str()
            .and_then(|name| super::inventory::file_by_path(&self.files, name))
        {
            return Some(file);
        }
        // Manifests can also cite inputs owned by other generations or loose
        // source files. Reject those before scanning for equivalent spellings.
        if !path.starts_with(&self.head.payload_path) {
            return None;
        }
        self.files.iter().find(|file| Path::new(&file.path) == path)
    }
}

impl Database {
    /// Whether exact-request reuse can find any retained result for this stage.
    pub fn has_generation_history(
        &self,
        group: OutputGroup,
        stage: &str,
        subject: &str,
    ) -> Result<bool> {
        self.read_row(
            "SELECT EXISTS(SELECT 1 FROM artifact_generations g
             WHERE g.project_id=?1 AND g.output_group=?2 AND g.stage=?3
             AND g.subject=?4 AND g.state='COMMITTED'
             AND NOT EXISTS(SELECT 1 FROM generation_retirements r WHERE r.generation_id=g.generation_id))",
            params![self.project_id(), group.as_str(), stage, subject],
            |row| row.get(0),
        )
    }

    /// All committed request variants for one output subject, including results
    /// that are no longer selected. Payload validity requires explicit verification.
    pub fn committed_generation_history(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Vec<GenerationHead>> {
        self.read_generation_history(
            group,
            subject,
            generation_history!("0", "", "", ""),
            params![self.project_id(), group.as_str(), subject],
            |_, _, _| Ok(()),
        )
    }

    /// Exact scoped request lookup, preferring the selected result and then the
    /// most recently committed candidate. This is discovery, not validity proof.
    /// The requests of the committed generations of a subject.
    pub fn generation_requests(
        &self,
        group: OutputGroup,
        stage: &str,
        subject: &str,
    ) -> Result<Vec<String>> {
        self.read(|connection| {
            let mut statement = connection.prepare_cached(
                "SELECT DISTINCT request_sha256 FROM artifact_generations
                 WHERE project_id=?1 AND output_group=?2 AND subject=?3 AND stage=?4
                 AND state='COMMITTED' ORDER BY request_sha256",
            )?;
            let selection = params![self.project_id(), group.as_str(), subject, stage];
            let requests = statement.query_map(selection, |row| row.get(0))?;
            Ok(requests.collect::<rusqlite::Result<_>>()?)
        })
    }

    pub fn generation_candidates(
        &self,
        group: OutputGroup,
        stage: &str,
        subject: &str,
        requests: &[&str],
    ) -> Result<Vec<GenerationHead>> {
        self.read_generation_history(
            group,
            subject,
            generation_history!(
                "",
                "",
                " AND g.stage=?4 AND g.request_sha256 IN (SELECT value FROM json_each(?5))"
            ),
            params![
                self.project_id(),
                group.as_str(),
                subject,
                stage,
                serde_json::to_string(requests)?
            ],
            |head, _, _| {
                anyhow::ensure!(
                    head.stage == stage && requests.contains(&head.request_sha256.as_str()),
                    "indexed request differs from its committed seal"
                );
                Ok(())
            },
        )
    }

    /// Resolve reference history by policy before the original inputs are known.
    pub fn generation_policy_candidates(
        &self,
        group: OutputGroup,
        stage: &str,
        subject: &str,
        policy: &str,
    ) -> Result<Vec<GenerationHead>> {
        self.read_generation_history(
            group,
            subject,
            generation_history!(
                ", r.request_sha256, r.request_json",
                "JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256",
                " AND g.stage=?4 AND r.stage=?4 AND r.policy_sha256=?5"
            ),
            params![self.project_id(), group.as_str(), subject, stage, policy],
            |head, row, checks| {
                anyhow::ensure!(head.stage == stage && head.request_sha256 == self.inspection_str(row, 4)?,
                    "request policy differs from its committed index");
                super::requests::validate_request(stage, &head.request_sha256, policy, self.inspection_str(row, 5)?, checks)?;
                Ok(())
            },
        )
    }

    fn read_generation_history(
        &self,
        group: OutputGroup,
        subject: &str,
        sql: &str,
        params: impl rusqlite::Params,
        validate: impl Fn(&GenerationHead, &rusqlite::Row<'_>, &Fence<'_>) -> Result<()>,
    ) -> Result<Vec<GenerationHead>> {
        self.check_job()?;
        // An atomic handle holds its transaction mutex while reading. Check
        // ownership on either side of that read without reentering the mutex.
        let checks = if self.has_atomic_session() {
            Fence::never()
        } else {
            self.ownership_fence(None)
        };
        let mut heads = self.read(|conn| {
            let mut query = conn.prepare_cached(sql)?;
            let mut rows = query.query(params)?;
            let mut budget = self.inspection_budget();
            let mut bytes = 0;
            let mut heads = Vec::new();
            while let Some(row) = rows.next()? {
                checks.poll()?;
                budget.charge_columns(row, 0..3)?;
                let id = self.inspection_str(row, 0)?;
                let inventory = self.inspection_str(row, 3)?;
                let head = self
                    .validate_seal(id, group, subject, Some(inventory))?
                    .head;
                validate(&head, row, &checks)?;
                self.charge_reuse_head(&head, &mut bytes, &checks)?;
                heads.push((
                    row.get::<_, bool>(2)?,
                    row.get::<_, Option<String>>(1)?,
                    head,
                ));
            }
            Ok(heads)
        })?;
        // Sort the decoded heads in memory. A SQL ORDER BY could copy all the
        // inventories into SQLite's memory-backed sorter before yielding a row.
        heads.sort_unstable_by(|(a_selected, a_time, a), (b_selected, b_time, b)| {
            (b_selected, b_time, &b.generation_id).cmp(&(a_selected, a_time, &a.generation_id))
        });
        self.check_job()?;
        Ok(heads.into_iter().map(|(_, _, head)| head).collect())
    }

    fn charge_reuse_head(
        &self,
        head: &GenerationHead,
        bytes: &mut u64,
        fence: &Fence<'_>,
    ) -> Result<()> {
        if let Some(limits) = self.inspection_limits {
            *bytes = bytes
                .checked_add(crate::util::json_size_checked(head, fence)?)
                .context("generation reuse collection estimate overflow")?;
            if *bytes > limits.max_json_bytes {
                return Err(tag(
                    anyhow::anyhow!(
                        "generation reuse heads exceed their admitted inspection byte limit"
                    ),
                    Condition::ResourceRefused,
                ));
            }
        }
        Ok(())
    }

    /// Hash payloads before the short selection transaction. Pruned registered
    /// FASTQs are restored to the registry only when present. Their sealed pruning
    /// authorization remains mandatory; reports and count outputs cannot be pruned.
    pub fn prepare_generation_reuse(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<Option<VerifiedGenerationReuse>> {
        self.prepare_matching_reuse(head, fence, true, |_, _| Ok(Some(())))
            .map(|candidate| candidate.map(|(reuse, ())| reuse))
    }

    /// Screen a retained generation by its catalog inventory before reading
    /// the full payload. A caller reading any file during screening must
    /// authenticate it against the supplied witness. The storage layer checks
    /// the complete payload after screening and immediately before selection.
    /// All registered outputs must still be present.
    pub fn reattach_matching_generation<E, T>(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
        screen: impl FnOnce(ReuseCandidate<'_>, &Fence<'_>) -> Result<Option<E>>,
        complete: impl FnOnce(&Database, E) -> Result<T>,
    ) -> Result<Option<T>> {
        let Some((reuse, evidence)) = self.prepare_matching_reuse(head, fence, false, screen)?
        else {
            return Ok(None);
        };
        self.commit_reuse(reuse, fence, false, |db| complete(db, evidence))
            .map(Some)
    }

    /// Screen the original registrations before payload verification can remove
    /// pruned entries. The verified token enables a later fenced binding and
    /// selection. Any reads in the screen must authenticate the supplied bytes.
    pub fn prepare_matching_reuse<E>(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
        allow_pruned: bool,
        screen: impl FnOnce(ReuseCandidate<'_>, &Fence<'_>) -> Result<Option<E>>,
    ) -> Result<Option<(VerifiedGenerationReuse, E)>> {
        let checks = self.ownership_fence(Some(fence));
        let pin = super::GenerationStorePin::acquire(self.path(), &checks)?;
        let candidate = self.read_optional(
            REUSE_CANDIDATE,
            params![
                self.project_id(),
                head.generation_id,
                head.output_group.as_str(),
                head.subject,
                head.stage,
                head.request_sha256
            ],
            |row| {
                let records_json = self.inspection_text(row, 1)?;
                let seal = self.validate_seal(
                    &head.generation_id,
                    head.output_group,
                    &head.subject,
                    Some(self.inspection_str(row, 0)?),
                )?;
                let expected_head = self.reuse_selected_head(row, &seal.head)?;
                Ok((seal, records_json, expected_head))
            },
        )?;
        let Some((seal, records_json, expected_head)) = candidate else {
            return Ok(None);
        };
        if seal.head != *head {
            return Ok(None);
        }
        let mut records: Vec<ArtifactRecord> = serde_json::from_str(&records_json)?;
        if records.is_empty() || self.mismatched_output(&seal, &records, &checks)?.is_some() {
            return Ok(None);
        }
        let candidate = ReuseCandidate {
            seal: &seal,
            records: &records,
            is_selected: expected_head.as_ref() == Some(head),
        };
        let Some(evidence) = screen(candidate, &checks)? else {
            return Ok(None);
        };
        let Some(((), present)) = self.with_verified_seal(&seal, &checks, |_| ())? else {
            return Ok(None);
        };
        let count = records.len();
        records.retain(|record| present.present_file(&record.path).is_some());
        if records.is_empty() || (!allow_pruned && records.len() != count) {
            return Ok(None);
        }
        checks.poll()?;
        let reuse = VerifiedGenerationReuse {
            _pin: pin,
            project_id: self.project_id().into(),
            seal,
            records,
            records_json,
            expected_head,
            input_binding: None,
        };
        Ok(Some((reuse, evidence)))
    }

    fn reuse_selected_head(
        &self,
        row: &rusqlite::Row<'_>,
        head: &GenerationHead,
    ) -> Result<Option<GenerationHead>> {
        Ok(match self.inspection_optional_str(row, 2)? {
            Some(id) if id == head.generation_id => Some(head.clone()),
            Some(id) => Some(
                self.validate_seal(
                    id,
                    head.output_group,
                    &head.subject,
                    self.inspection_optional_str(row, 3)?,
                )?
                .head,
            ),
            None => None,
        })
    }

    /// Select a verified historical generation without modifying any payload or
    /// producer metadata. Registry, head, callback and new attempt success commit
    /// together. The callback must perform only catalog/state/event operations.
    pub fn reattach_generation<T>(
        &self,
        reuse: VerifiedGenerationReuse,
        fence: &Fence<'_>,
        complete: impl FnOnce(&Database) -> Result<T>,
    ) -> Result<T> {
        self.commit_reuse(reuse, fence, true, complete)
    }

    fn commit_reuse<T>(
        &self,
        reuse: VerifiedGenerationReuse,
        fence: &Fence<'_>,
        recheck_payload: bool,
        complete: impl FnOnce(&Database) -> Result<T>,
    ) -> Result<T> {
        if reuse.project_id != self.project_id() {
            bail!("verified generation belongs to another project");
        }
        let identity = self
            .job
            .as_ref()
            .context("generation reuse requires an owned job")?;
        fence.check_now()?;
        let checks = self.ownership_fence(Some(fence));
        // Other validation may have happened since preparation. Recheck outside
        // the writer transaction, as for fresh generation publication.
        if recheck_payload && !self.verify_seal(&reuse.seal, &checks)? {
            return Err(Condition::InputChanged
                .with_message("historical payload changed after verification"));
        }
        if let Some(binding) = &reuse.input_binding {
            self.verify_input_binding(binding, fence)?;
        }
        let head = &reuse.seal.head;
        checks.check_now()?;
        self.atomic(|db| {
            db.read(|conn| {
                let (stage, run, resource, request): (String, Option<String>, String, Option<String>) = conn.query_row(
                    "SELECT stage,run_accession,resource,request_sha256 FROM job_attempts WHERE attempt_id=?1",
                    [&identity.attempt_id], |row| Ok((row.get(0)?,row.get(1)?,row.get(2)?,row.get(3)?)))?;
                let scope_matches = head.output_group
                    .attempt_subject(db.project_id(), run.as_deref(), &resource)
                    .is_ok_and(|subject| subject == head.subject);
                let stage_matches = stage == head.stage || (stage == "extract_source"
                    && head.output_group == OutputGroup::Extract && head.stage == "extract"
                    && reuse.input_binding.is_some());
                if !stage_matches || !scope_matches || request.as_deref() != Some(&head.request_sha256) {
                    return Err(Condition::InvalidInput.with_message(
                        "historical generation does not match the owning attempt's scope and request",
                    ));
                }
                conn.query_optional_cached(REUSE_CANDIDATE,
                    params![db.project_id(),head.generation_id,head.output_group.as_str(),head.subject,head.stage,head.request_sha256],
                    |row| {
                        if db.inspection_str(row, 1)? != reuse.records_json
                            || serde_json::from_str::<Seal>(db.inspection_str(row, 0)?)? != reuse.seal {
                            return Err(Condition::InputChanged.with_message("reuse candidate changed after verification"));
                        }
                        if db.reuse_selected_head(row, head)? != reuse.expected_head {
                            return Err(Condition::InputChanged.with_message("selected generation changed after reuse preparation"));
                        }
                        Ok(())
                    },
                )?.ok_or_else(|| Condition::InputChanged.with_message("reuse candidate is no longer committed"))
            })?;
            if !db.lineage_matches_catalog(&reuse.seal)? {
                return Err(Condition::InputChanged.with_message("historical generation lineage changed after verification"));
            }
            if let Some(binding) = &reuse.input_binding {
                db.verify_input_binding_catalog(binding, head)?;
            }
            db.install_generation_selection(head, &reuse.records, reuse.input_binding.as_ref())?;
            let result = complete(db)?;
            db.append_event(&head.stage, head.run_accession(), "selected verified committed generation", serde_json::json!({
                "generation_id": head.generation_id,
                "producer_attempt_id": head.attempt_id,
                "reuse_attempt_id": identity.attempt_id,
                "request_sha256": head.request_sha256,
                "previous_generation_id": reuse.expected_head.as_ref().map(|h| &h.generation_id),
            }))?;
            db.complete_owned_job(JobOutcome::Succeeded, None)?;
            Ok(result)
        })
    }
}
