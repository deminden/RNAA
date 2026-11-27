use super::*;
use crate::generations::lineage::seal_digest;

impl Database {
    pub(super) fn incomplete_cleanup_groups(
        &self,
        values: &[Descriptor],
    ) -> Result<BTreeMap<String, String>> {
        let family = |kind: &str| {
            if ArtifactKind::is_raw_fastq_name(kind) {
                Some(false)
            } else {
                ArtifactKind::is_trimmed_fastq_name(kind).then_some(true)
            }
        };
        let mut groups = BTreeMap::<(&str, bool), Vec<&Descriptor>>::new();
        for value in values {
            if let Some(family) = family(&value.source.kind) {
                groups.entry((&value.run, family)).or_default().push(value);
            }
        }
        let mut held = BTreeMap::new();
        for ((run, group), members) in groups {
            let selection = self
                .selected_generation(OutputGroup::Quant, run)?
                .context("cleanup count consumer disappeared")?;
            let mut expected = selection
                .inputs()
                .iter()
                .filter(|input| family(&input.kind) == Some(group))
                .collect::<Vec<_>>();
            let mut actual = members
                .iter()
                .map(|value| &value.source)
                .collect::<Vec<_>>();
            expected.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
            actual.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
            if members
                .iter()
                .any(|value| value.consumer != selection.head().generation_id)
                || expected != actual
            {
                held.insert(run.to_owned(), "registered FASTQs are not the complete original/trimmed input group consumed by the selected counts".into());
            }
        }
        Ok(held)
    }
    pub(super) fn verify_trash_descriptor(&self, value: &Descriptor) -> Result<()> {
        let root = self.canonical_project_root()?;
        let source = Path::new(&value.canonical_source);
        if value.schema_version != 1
            || value.project_id != self.project_id()
            || uuid::Uuid::parse_str(&value.trash_id).is_err()
            || uuid::Uuid::parse_str(&value.operation_id).is_err()
            || value.record.project_id != self.project_id()
            || value.record.run_accession.as_deref() != Some(&value.run)
            || !selected(value.mode, value.record.kind)
            || value.source.kind != value.record.kind.as_str()
            || !value.record.matches_witness(&value.source)
            || value.source.checksum_type != "sha256"
            || !super::super::valid_sha256(&value.source.checksum)
            || value.purge_after_ms < value.created_at_ms
            || !source.starts_with(&root)
            || source
                .components()
                .any(|part| matches!(part, std::path::Component::ParentDir))
            || [
                "trash",
                ".rnaa_support",
                ".rnaa_transfers",
                ".rnaa_codec_scratch",
            ]
            .iter()
            .any(|name| source.starts_with(root.join(name)))
        {
            bail!("invalid file cleanup ownership descriptor");
        }
        self.verify_trash_consumer(value)?;
        self.verify_trash_producer(value, &root)
    }

    fn verify_trash_consumer(&self, value: &Descriptor) -> Result<()> {
        let consumer = self
            .committed_seal(&value.consumer)?
            .context("file cleanup count consumer is missing")?;
        if consumer.head.output_group != OutputGroup::Quant
            || consumer.head.subject != value.run
            || seal_digest(&consumer)? != value.consumer_seal
            || quant_manifest_digest(&consumer) != Some(value.consumer_manifest.as_str())
            || !self.lineage_matches_catalog(&consumer)?
        {
            return Err(
                Condition::InputChanged.with_message("file cleanup count consumer proof changed")
            );
        }
        if fastq(value.record.kind) {
            if let Some(binding) = &value.binding {
                let binding = self
                    .read_binding_receipt(binding)?
                    .context("file cleanup input binding is missing")?;
                if binding.generation_id != value.consumer
                    || Some(binding.digest()?) != value.binding_sha256
                    || !binding.inputs.contains(&value.source)
                {
                    bail!("file cleanup binding differs from consumed inputs");
                }
                self.verify_input_binding_catalog(&binding, &consumer.head)?;
            } else if value.binding_sha256.is_some() || !consumer.inputs.contains(&value.source) {
                bail!("file cleanup lacks exact count input evidence");
            }
        } else {
            if value.record.kind != ArtifactKind::Sra
                || value.binding.is_some()
                || value.binding_sha256.is_some()
            {
                bail!("archive cleanup requires verified counts and separate archive ownership");
            }
            for input in &consumer.inputs {
                if canonical_missing_path(Path::new(&input.path))?
                    == Path::new(&value.canonical_source)
                {
                    bail!("archive cleanup cannot remove a direct count input");
                }
            }
        }
        Ok(())
    }

    fn verify_trash_producer(&self, value: &Descriptor, root: &Path) -> Result<()> {
        match (&value.producer, &value.producer_seal) {
            (Some(id), Some(hash)) => {
                let producer = self
                    .committed_seal(id)?
                    .context("file cleanup producer is missing")?;
                if producer.head.subject != value.run
                    || seal_digest(&producer)? != *hash
                    || !self.lineage_matches_catalog(&producer)?
                    || !(if value.record.kind == ArtifactKind::Sra {
                        producer.head.output_group == OutputGroup::Download
                    } else {
                        super::super::prunable_fastq(
                            producer.head.output_group,
                            value.source.kind.as_str(),
                        )
                    })
                {
                    bail!("file cleanup producer differs from sealed input ownership");
                }
                let source = value.source.at_path(Path::new(&value.canonical_source));
                let records: Vec<ArtifactRecord> =
                    self.registered_outputs(&producer, &self.ownership_fence(None))?;
                if !records.iter().any(|record| {
                    record.kind == value.record.kind && record.matches_witness(&source)
                }) {
                    return Err(Condition::InputChanged
                        .with_message("file cleanup producer kind or registration changed"));
                }
            }
            (None, None) => {
                if Path::new(&value.canonical_source).starts_with(root.join(".rnaa_generations")) {
                    bail!("managed cleanup file has no sealed producer");
                }
            }
            _ => bail!("incomplete file cleanup producer proof"),
        }
        Ok(())
    }
    pub(super) fn prepare_trash_descriptor(
        &self,
        record: &ArtifactRecord,
        operation: &str,
        mode: CleanupMode,
        days: u64,
        multiplicity: &BTreeMap<String, usize>,
    ) -> Result<Descriptor> {
        let run = record
            .run_accession
            .as_deref()
            .context("cleanup input has no run")?;
        let current = self
            .get_run_for_ingest(run)?
            .context("cleanup run is missing")?;
        let canonical = canonical_missing_path(Path::new(&record.path))?;
        if multiplicity.get(canonical.to_string_lossy().as_ref()) != Some(&1) {
            bail!("source has multiple active registrations; ownership is not exclusive");
        }
        let metadata = fs::symlink_metadata(&canonical)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if metadata.nlink() != 1 {
                bail!("cleanup requires an exclusively owned file with no hardlink aliases");
            }
        }
        if !metadata.is_file() {
            bail!("cleanup source must be a regular file");
        }
        let source = ManifestArtifact::from(record);
        if source.checksum_type != "sha256" || !source.matches_file()? {
            bail!("cleanup requires a matching SHA-256 input registration");
        }
        let selection = self
            .selected_generation(OutputGroup::Quant, run)?
            .context("cleanup requires a committed native count result")?;
        let consumer = &selection.seal;
        if self.generation_retired(&consumer.head.generation_id)? || !self.verify_seal(consumer)? {
            bail!("count generation failed cleanup verification");
        }
        let manifest = quant_manifest_digest(consumer)
            .context("count result lacks a sealed manifest")?
            .to_string();
        let (binding, binding_sha256) = if fastq(record.kind) && !consumer.inputs.contains(&source)
        {
            let binding = selection
                .binding
                .as_ref()
                .context("cleanup input is absent from count provenance")?;
            self.verify_input_binding(binding, &crate::Fence::never())?;
            if !binding.inputs.contains(&source) {
                bail!("cleanup input is absent from the selected count binding");
            }
            (Some(binding.binding_id.clone()), Some(binding.digest()?))
        } else {
            (None, None)
        };
        let owners: Vec<String> = self.read(|conn| {
            conn.query_collect(
                "SELECT f.generation_id FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id
                 WHERE g.project_id=?1 AND g.state='COMMITTED' AND f.path=?2 AND f.sha256=?3 AND f.bytes=?4",
                params![self.project_id(),canonical.to_string_lossy(),source.checksum,i64::try_from(source.bytes)?],
                |row| Ok(row.get(0)?),
            )
        })?;
        if owners.len() > 1 {
            bail!("cleanup input has ambiguous producer ownership");
        }
        let producer = owners.first().cloned();
        let producer_seal = if let Some(id) = &producer {
            let producer = self
                .committed_seal(id)?
                .context("cleanup producer disappeared")?;
            if self.generation_retired(id)? || !self.verify_seal(&producer)? {
                return Err(
                    Condition::InputChanged.with_message("cleanup producer failed verification")
                );
            }
            Some(seal_digest(&producer)?)
        } else {
            None
        };
        let created = now_ms()?;
        let expiry = trash_deadline_ms(created, days)?;
        let value = Descriptor {
            schema_version: 1,
            trash_id: uuid::Uuid::new_v4().to_string(),
            operation_id: operation.into(),
            project_id: self.project_id().into(),
            run: run.into(),
            layout: current.library_layout,
            source_selection: digest(serde_json::to_vec(&current.remote_files)?),
            record: record.clone(),
            source,
            canonical_source: canonical.display().to_string(),
            producer,
            producer_seal,
            consumer: consumer.head.generation_id.clone(),
            consumer_seal: seal_digest(consumer)?,
            consumer_manifest: manifest,
            binding,
            binding_sha256,
            mode,
            created_at_ms: created,
            purge_after_ms: expiry,
        };
        self.verify_trash_descriptor(&value)?;
        Ok(value)
    }
    pub(in crate::generations) fn file_trash_pruning_authorized(
        &self,
        producer: &Seal,
        file: &ManifestArtifact,
    ) -> Result<bool> {
        for row in self.file_trash_rows_filtered(None, Some(&file.path))? {
            let value = &row.descriptor;
            if row.active_absence()
                && value.producer.as_deref() == Some(&producer.head.generation_id)
                && value.canonical_source == file.path
                && value.source.same_content(file)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
    pub(crate) fn file_trash_retained_inputs(
        &self,
        run: &str,
    ) -> Result<Vec<crate::fingerprint::RetainedInput>> {
        Ok(self
            .file_trash_rows_filtered(Some(run), None)?
            .into_iter()
            .filter(|row| {
                row.active_absence()
                    && row.descriptor.run == run
                    && fastq(row.descriptor.record.kind)
            })
            .map(|row| crate::fingerprint::RetainedInput {
                generation_sha256: row.descriptor.consumer_manifest,
                artifact: row.descriptor.source,
            })
            .collect())
    }
    pub(in crate::generations) fn file_trash_generation_links(
        &self,
    ) -> Result<Vec<GenerationLink>> {
        Ok(self
            .file_trash_rows()?
            .into_iter()
            .map(|row| {
                let pin = matches!(
                    row.state.as_str(),
                    "MOVING" | "TRASHED" | "RESTORING" | "PURGING"
                );
                let absence = row.active_absence();
                GenerationLink {
                    producer: row.descriptor.producer,
                    consumer: row.descriptor.consumer,
                    restorable: pin,
                    absence,
                }
            })
            .collect())
    }
}
