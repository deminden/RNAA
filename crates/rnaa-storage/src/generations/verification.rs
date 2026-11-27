use super::*;
use crate::error::Condition;
use std::borrow::Borrow;

impl SelectedGeneration {
    /// Check the payload of the observed seal under the normal generation pin.
    pub fn verify_payload(&self, db: &Database, fence: &Fence<'_>) -> Result<bool> {
        Ok(self.with_verified_payload(db, fence, |_| Ok(()))?.is_some())
    }

    /// Verify the observed seal and read its registered outputs under one pin.
    pub fn verified_output_artifacts(
        &self,
        db: &Database,
        fence: &Fence<'_>,
    ) -> Result<Option<Vec<ManifestArtifact>>> {
        self.with_verified_payload(db, fence, |checks| self.output_artifacts(db, checks))
    }

    fn with_verified_payload<T>(
        &self,
        db: &Database,
        fence: &Fence<'_>,
        read: impl FnOnce(&Fence<'_>) -> Result<T>,
    ) -> Result<Option<T>> {
        db.with_verified_selection(
            Some(self.head()),
            || Ok(Some(&self.seal)),
            fence,
            |_, _, checks| read(checks),
        )
    }
}

// Keep missing or mismatched inventory rows visible so seal validation fails.
macro_rules! selected_seals {
    ($filter:literal) => {
        selected_seals!($filter, "")
    };
    ($filter:literal, $extra_columns:literal) => {
        concat!(
            "SELECT h.generation_id, h.output_group, h.subject, g.inventory_json",
            $extra_columns,
            " FROM generation_heads h
             LEFT JOIN artifact_generations g ON g.generation_id = h.generation_id
               AND g.state = 'COMMITTED' AND g.project_id = h.project_id
               AND g.output_group = h.output_group AND g.subject = h.subject
             WHERE h.project_id = ?1 AND ",
            $filter
        )
    };
}

impl Database {
    /// Load absence evidence once during a pass that checks several inputs.
    pub fn retained_input_matches(
        &self,
        run: &str,
        input: &ManifestArtifact,
        evidence: &mut Option<Vec<ManifestArtifact>>,
    ) -> Result<bool> {
        let evidence = match evidence {
            Some(evidence) => evidence,
            None => evidence.insert(self.verified_retained_inputs(run)?),
        };
        Ok(evidence.contains(input))
    }

    pub fn verified_retained_inputs(&self, run: &str) -> Result<Vec<ManifestArtifact>> {
        self.verify_retained_input_records(
            run,
            &self.permanent_retained_inputs(run)?,
            &self.file_trash_retained_inputs(run)?,
        )
    }

    pub(super) fn verify_retained_input_records(
        &self,
        run: &str,
        retained: &[crate::fingerprint::RetainedInput],
        trashed: &[crate::fingerprint::RetainedInput],
    ) -> Result<Vec<ManifestArtifact>> {
        let mut verified = Vec::new();
        // File trash reads already verify the durable receipt, producer, and
        // exact consuming seal or binding. Only permanent receipts need lookup.
        for item in trashed {
            if !verified.contains(&item.artifact) {
                verified.push(item.artifact.clone());
            }
        }
        if retained.is_empty() {
            return Ok(verified);
        }
        let digests: std::collections::BTreeSet<_> = retained
            .iter()
            .map(|item| &item.generation_sha256)
            .collect();
        self.read(|connection| {
            // The file index narrows discovery. Only the validated seal can
            // prove that the digest identifies a count manifest and its inputs.
            let mut query = connection.prepare_cached(
                "SELECT g.generation_id, g.inventory_json FROM artifact_generations g
                 WHERE g.project_id=?1 AND g.output_group='quant' AND g.subject=?2
                 AND g.state='COMMITTED' AND EXISTS (
                     SELECT 1 FROM generation_files f WHERE f.generation_id=g.generation_id
                     AND f.sha256 IN (SELECT value FROM json_each(?3))
                 )",
            )?;
            let mut rows = query.query(params![
                self.project_id(),
                run,
                serde_json::to_string(&digests)?
            ])?;
            let mut budget = self.inspection_budget();
            while let Some(row) = rows.next()? {
                budget.charge_columns(row, 0..1)?;
                let seal = self.validate_seal(
                    self.inspection_str(row, 0)?,
                    OutputGroup::Quant,
                    run,
                    Some(self.inspection_str(row, 1)?),
                )?;
                let Some(manifest) = quant_manifest_digest(&seal) else {
                    continue;
                };
                for item in retained {
                    if item.generation_sha256 == manifest
                        && seal.inputs.contains(&item.artifact)
                        && !verified.contains(&item.artifact)
                    {
                        verified.push(item.artifact.clone());
                    }
                }
            }
            Ok(())
        })?;
        for item in retained {
            if !verified.contains(&item.artifact)
                && self.binding_retention_verified(run, &item.generation_sha256, &item.artifact)?
            {
                verified.push(item.artifact.clone());
            }
        }
        Ok(verified)
    }

    pub fn generation_heads(&self) -> Result<Vec<GenerationHead>> {
        self.selected_generation_heads("1", [self.project_id()])
    }

    pub fn generation_heads_for_group(&self, group: OutputGroup) -> Result<Vec<GenerationHead>> {
        self.selected_generation_heads("h.output_group = ?2", [self.project_id(), group.as_str()])
    }

    /// Read selected quantification heads and the registered mapping diagnostics
    /// for the requested runs from the same catalog snapshot.
    pub fn quant_heads_with_run_info(
        &self,
        runs: &std::collections::BTreeSet<&str>,
        fence: &Fence<'_>,
    ) -> Result<Vec<(GenerationHead, Option<ManifestArtifact>)>> {
        self.read(|connection| {
            let mut query = connection.prepare(selected_seals!(
                "h.output_group = 'quant' ORDER BY h.subject",
                ", g.artifacts_json"
            ))?;
            query
                .query_and_then([self.project_id()], |row| {
                    fence.poll()?;
                    let seal = self.decode_seal_row(row)?;
                    let info = if runs.contains(seal.head.subject.as_str()) {
                        self.decode_registered_outputs(&seal, self.inspection_str(row, 4)?, fence)?
                            .into_iter()
                            .find(|record| record.kind == ArtifactKind::QuantRunInfo)
                            .map(ManifestArtifact::from)
                    } else {
                        None
                    };
                    Ok((seal.head, info))
                })?
                .collect()
        })
    }

    pub fn generation_heads_for_subjects<'a>(
        &self,
        group: OutputGroup,
        subjects: impl IntoIterator<Item = &'a str>,
    ) -> Result<Vec<GenerationHead>> {
        let subjects: Vec<_> = subjects.into_iter().collect();
        if subjects.is_empty() {
            return Ok(Vec::new());
        }
        let subjects = serde_json::to_string(&subjects)?;
        self.selected_generation_heads(
            "h.output_group = ?2 AND h.subject IN (SELECT value FROM json_each(?3))",
            [self.project_id(), group.as_str(), &subjects],
        )
    }

    pub(crate) fn quant_run_generation_heads(&self, run: &str) -> Result<Vec<GenerationHead>> {
        self.selected_generation_heads(
            "h.output_group IN ('download', 'extract', 'quant') AND h.subject = ?2",
            [self.project_id(), run],
        )
    }

    fn selected_generation_heads(
        &self,
        filter: &str,
        params: impl rusqlite::Params,
    ) -> Result<Vec<GenerationHead>> {
        self.read(|connection| {
            let sql = format!(
                "{}{filter} ORDER BY h.output_group, h.subject",
                selected_seals!(
                    "",
                    ", EXISTS(SELECT 1 FROM generation_retirements r WHERE r.generation_id=h.generation_id)"
                )
            );
            let mut query = connection.prepare_cached(&sql)?;
            query
                .query_and_then(params, |row| {
                    let head = self.decode_seal_row(row)?.head;
                    if row.get::<_, bool>(4)? {
                        return Err(Condition::InputChanged.with_message("selected generation is retired; restore it before opening its paths"));
                    }
                    Ok(head)
                })?
                .collect()
        })
    }

    pub fn generation_head(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<GenerationHead>> {
        Ok(self.current_seal(group, subject)?.map(|seal| seal.head))
    }

    /// Read the selected head and validate its registered outputs in one snapshot.
    /// This reads catalog evidence without opening the payload.
    pub fn selected_generation_outputs(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<(GenerationHead, Vec<ManifestArtifact>)>> {
        self.read_optional(
            selected_seals!(
                "h.output_group = ?2 AND h.subject = ?3",
                ", g.artifacts_json"
            ),
            params![self.project_id(), group.as_str(), subject],
            |row| {
                let seal = self.decode_seal_row(row)?;
                let outputs = self
                    .decode_registered_outputs(
                        &seal,
                        self.inspection_str(row, 4)?,
                        &Fence::never(),
                    )?
                    .into_iter()
                    .map(ManifestArtifact::from)
                    .collect();
                Ok((seal.head, outputs))
            },
        )
    }

    pub(super) fn current_seal(&self, group: OutputGroup, subject: &str) -> Result<Option<Seal>> {
        self.read_optional(
            selected_seals!("h.output_group = ?2 AND h.subject = ?3"),
            params![self.project_id(), group.as_str(), subject],
            |row| self.decode_seal_row(row),
        )
    }

    pub(super) fn decode_seal_row(&self, row: &rusqlite::Row<'_>) -> Result<Seal> {
        self.validate_seal(
            self.inspection_str(row, 0)?,
            self.inspection_str(row, 1)?.parse()?,
            self.inspection_str(row, 2)?,
            self.inspection_optional_str(row, 3)?,
        )
    }

    pub(crate) fn validate_seal(
        &self,
        id: &str,
        group: OutputGroup,
        subject: &str,
        json: Option<&str>,
    ) -> Result<Seal> {
        let json =
            json.context("current generation is incomplete or belongs to another output group")?;
        let seal: Seal = serde_json::from_str(json)?;
        if seal.lineage_version != 1 {
            return Err(Condition::InputChanged.with_message(format_args!(
                "generation {id} uses unsupported lineage version {}; rerun its producer in a current project",
                seal.lineage_version
            )));
        }
        let expected = self
            .canonical_project_root()?
            .join(".rnaa_generations")
            .join(id)
            .join("payload");
        let mut unique = std::collections::BTreeSet::new();
        if uuid::Uuid::parse_str(id).is_err()
            || seal.schema_version != 1
            || seal.head.generation_id != id
            || seal.head.output_group != group
            || seal.head.subject != subject
            || seal.head.payload_path != expected
            || seal.files.is_empty()
            || seal.files.iter().any(|file| {
                !Path::new(&file.path).starts_with(&expected)
                    || !unique.insert(&file.path)
                    || file.checksum_type != "sha256"
                    || !valid_sha256(&file.checksum)
                    || Path::new(&file.path)
                        .components()
                        .any(|part| matches!(part, std::path::Component::ParentDir))
            })
            || !valid_sha256(&seal.head.request_sha256)
            || seal
                .inputs
                .iter()
                .any(|input| input.checksum_type != "sha256" || !valid_sha256(&input.checksum))
        {
            bail!("invalid committed generation inventory");
        }
        Ok(seal)
    }

    /// A published generation requires its durable seal witness and the exact
    /// complete file inventory to verify. Legacy files alone are not a generation.
    pub fn verify_generation(&self, group: OutputGroup, subject: &str) -> Result<bool> {
        Ok(self
            .with_verified_selection(
                None,
                || self.current_seal(group, subject),
                &Fence::never(),
                |_, _, _| Ok(()),
            )?
            .is_some())
    }

    pub fn verify_generation_head(&self, head: &GenerationHead) -> Result<bool> {
        self.verify_generation_head_checked(head, &Fence::never())
    }

    pub fn verify_generation_head_checked(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        Ok(self
            .with_verified_generation(head, fence, |_, _, _| Ok(()))?
            .is_some())
    }

    /// Require the expected payload to be present and authenticated in the
    /// verified generation. A pruning receipt proves lineage, but supplies no bytes.
    pub fn verify_present_generation_output(
        &self,
        head: &GenerationHead,
        output: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        Ok(self
            .with_verified_generation(head, fence, |_, present, _| {
                Ok(present.iter().any(|file| file.same_file_identity(output)))
            })?
            .unwrap_or(false))
    }

    /// Verify that this exact head is still selected and its complete payload is valid.
    pub fn verify_selected_generation_head(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        Ok(self
            .with_verified_selection(
                Some(head),
                || self.current_seal(head.output_group, &head.subject),
                fence,
                |_, _, _| Ok(()),
            )?
            .is_some())
    }

    pub(super) fn with_verified_generation<T>(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
        read: impl FnOnce(&Seal, &[&ManifestArtifact], &Fence<'_>) -> Result<T>,
    ) -> Result<Option<T>> {
        self.with_verified_selection(
            Some(head),
            || self.committed_seal(&head.generation_id),
            fence,
            read,
        )
    }

    pub(super) fn with_verified_selection<T, S: Borrow<Seal>>(
        &self,
        expected: Option<&GenerationHead>,
        select: impl FnOnce() -> Result<Option<S>>,
        fence: &Fence<'_>,
        read: impl FnOnce(&S, &[&ManifestArtifact], &Fence<'_>) -> Result<T>,
    ) -> Result<Option<T>> {
        let checks = self.ownership_fence(Some(fence));
        checks.poll()?;
        let _pin = if self.generation_maintenance {
            None
        } else {
            Some(pins::read_lock_checked(self.path(), &checks)?)
        };
        if let Some(head) = expected
            && self.generation_retired(&head.generation_id)?
        {
            return Ok(None);
        }
        let Some(selection) = select()? else {
            return Ok(None);
        };
        let seal = selection.borrow();
        if expected.is_some_and(|head| seal.head != *head)
            || (expected.is_none() && self.generation_retired(&seal.head.generation_id)?)
        {
            return Ok(None);
        }
        let Some(((), present)) = self.with_verified_seal(seal, &checks, |_| ())? else {
            return Ok(None);
        };
        read(&selection, &present, &checks).map(Some)
    }

    pub(super) fn verify_seal(&self, seal: &Seal) -> Result<bool> {
        self.verify_seal_with_checks(seal, &self.ownership_fence(None))
    }

    /// The supplied fence already checks this catalog's ownership.
    pub(super) fn verify_seal_with_checks(&self, seal: &Seal, checks: &Fence<'_>) -> Result<bool> {
        Ok(self.with_verified_seal(seal, checks, |_| ())?.is_some())
    }

    pub(super) fn with_verified_seal<'a, T>(
        &self,
        seal: &'a Seal,
        checks: &Fence<'_>,
        evidence: impl FnOnce(Vec<u8>) -> T,
    ) -> Result<Option<(T, Vec<&'a ManifestArtifact>)>> {
        checks.poll()?;
        if self.lineage_matches_catalog(seal)?
            && let Some(witness) = self.verified_seal_witness(seal, checks)?
        {
            let evidence = evidence(witness);
            return Ok(self
                .verified_seal_payload(seal, checks)?
                .map(|present| (evidence, present)));
        }
        Ok(None)
    }

    pub(super) fn verified_seal_witness(
        &self,
        seal: &Seal,
        checks: &Fence<'_>,
    ) -> Result<Option<Vec<u8>>> {
        if !seal.head.payload_path.is_dir() {
            return Ok(None);
        }
        let witness_path = seal
            .head
            .payload_path
            .parent()
            .context("generation has no root")?
            .join("seal.json");
        let witness_bytes = if self.inspection_limits.is_some() {
            Some(self.read_inspection_document(&witness_path, "seal witness", checks)?)
        } else {
            fs::read(&witness_path).ok()
        };
        checks.poll()?;
        Ok(witness_bytes.filter(|bytes| {
            serde_json::from_slice::<Seal>(bytes).is_ok_and(|witness| witness == *seal)
        }))
    }

    pub(super) fn verified_seal_payload<'a>(
        &self,
        seal: &'a Seal,
        checks: &Fence<'_>,
    ) -> Result<Option<Vec<&'a ManifestArtifact>>> {
        let mut missing: std::collections::BTreeMap<_, _> = seal
            .files
            .iter()
            .map(|file| (file.path.as_str(), file))
            .collect();
        let mut available = Vec::new();
        let mut uncached = Vec::new();
        for entry in inventory::payload_entries(
            &seal.head.payload_path,
            false,
            self.inspection_limits,
            checks,
        ) {
            let entry = entry?;
            if entry.file_type().is_dir() {
                continue;
            }
            let Some(path) = entry.path().to_str() else {
                return Ok(None);
            };
            let Some(file) = missing.remove(path) else {
                return Ok(None);
            };
            if file.kind != "GENERATION_FILE" {
                return Ok(None);
            }
            if matches!(
                seal.head.output_group,
                OutputGroup::Download | OutputGroup::Refs
            ) && self.restore_sealed_digest(&seal.head, file)
            {
                uncached.push(file);
            }
            if !file.matches_file_checked(checks)? {
                return Ok(None);
            }
            available.push(file);
        }
        let mut registry = None;
        for file in missing.values() {
            checks.poll()?;
            if !self.pruning_authorized(seal, file, &mut registry)? {
                return Ok(None);
            }
        }
        checks.poll()?;
        if !uncached.is_empty() {
            self.cache_sealed_digests(&seal.head, uncached);
        }
        Ok(Some(available))
    }

    pub(super) fn committed_seal(&self, id: &str) -> Result<Option<Seal>> {
        self.read_optional(
            "SELECT generation_id, output_group, subject, inventory_json FROM artifact_generations
             WHERE project_id = ?1 AND generation_id = ?2 AND state = 'COMMITTED'",
            params![self.project_id(), id],
            |row| self.decode_seal_row(row),
        )
    }

    fn pruning_authorized(
        &self,
        producer: &Seal,
        file: &ManifestArtifact,
        registry: &mut Option<Vec<ArtifactRecord>>,
    ) -> Result<bool> {
        if !producer.head.output_group.allows_pruned_inputs() {
            return Ok(false);
        }
        if self.file_trash_pruning_authorized(producer, file)? {
            return Ok(true);
        }
        let records = match registry {
            Some(records) => records,
            None => registry.insert(self.committed_registry(&producer.head.generation_id)?),
        };
        let Some(expected) = self.producer_fastq(producer, file, records) else {
            return Ok(false);
        };
        let receipts: Vec<_> = self.read_cached_rows(
            "SELECT consumer_generation_id, quant_manifest_sha256, artifact_json
            FROM generation_pruned_files WHERE project_id = ?1 AND run_accession = ?2
            AND producer_generation_id = ?3 AND path = ?4",
            params![
                self.project_id(),
                producer.head.subject,
                producer.head.generation_id,
                file.path
            ],
            |row| {
                Ok((
                    row.get::<_, String>(0)?,
                    row.get::<_, String>(1)?,
                    row.get::<_, String>(2)?,
                ))
            },
        )?;
        for (consumer, manifest, json) in receipts {
            let artifact: ManifestArtifact = serde_json::from_str(&json)?;
            if artifact != expected {
                continue;
            }
            let Some(consumer) = self.committed_seal(&consumer)? else {
                continue;
            };
            if consumer.head.output_group == OutputGroup::Quant
                && consumer.head.subject == producer.head.subject
                && consumer.inputs.contains(&artifact)
                && quant_manifest_digest(&consumer) == Some(manifest.as_str())
            {
                return Ok(true);
            }
        }
        self.binding_pruning_authorized(&producer.head, &expected, None)
    }

    pub(super) fn producer_fastq(
        &self,
        producer: &Seal,
        file: &ManifestArtifact,
        records: &[ArtifactRecord],
    ) -> Option<ManifestArtifact> {
        records
            .iter()
            .find(|record| {
                record.project_id == self.project_id()
                    && record.run_accession.as_deref() == Some(&producer.head.subject)
                    && prunable_fastq(producer.head.output_group, record.kind.as_str())
                    && file.checksum_type == "sha256"
                    && record.matches_witness(file)
            })
            .map(ManifestArtifact::from)
    }

    pub fn recover_generations(&self) -> Result<usize> {
        self.write(|connection| {
            Ok(connection.execute(
                "UPDATE artifact_generations SET state = 'ABANDONED'
            WHERE state IN ('BUILDING','SEALED') AND EXISTS(SELECT 1 FROM job_attempts j
                WHERE j.attempt_id = artifact_generations.attempt_id AND j.state <> 'RUNNING')",
                [],
            )?)
        })
    }
}
