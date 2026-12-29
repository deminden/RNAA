use super::*;
use crate::generations::{SelectedGeneration, bindings::BindingReceipt, lineage::seal_digest};

struct Candidate<'a> {
    order: usize,
    record: &'a ArtifactRecord,
    canonical: PathBuf,
}

struct CleanupRun {
    operation: String,
    mode: CleanupMode,
    layout: LibraryLayout,
    source_selection: String,
    selection: SelectedGeneration,
    seal: String,
    manifest: String,
    created: i64,
    expiry: i64,
}

impl Database {
    pub(super) fn plan_file_trash(
        &self,
        options: &FileCleanupOptions,
        report: &mut FileCleanupReport,
    ) -> Result<Vec<Descriptor>> {
        if options.mode == CleanupMode::None {
            return Ok(Vec::new());
        }
        let artifacts = self.list_artifacts()?;
        let root = self.canonical_project_root()?;
        let mut multiplicity = BTreeMap::<PathBuf, usize>::new();
        let mut groups = BTreeMap::<&str, Vec<Candidate<'_>>>::new();
        for (order, record) in artifacts.iter().enumerate() {
            let canonical = canonical_missing_path(Path::new(&record.path))?;
            *multiplicity.entry(canonical.clone()).or_default() += 1;
            if let Some(run) = record.run_accession.as_deref()
                && selected(options.mode, record.kind)
                && options.run.as_deref().is_none_or(|wanted| wanted == run)
            {
                groups.entry(run).or_default().push(Candidate {
                    order,
                    record,
                    canonical,
                });
            }
        }
        let mut entries = Vec::new();
        let mut prepared = Vec::new();
        for (run, candidates) in groups {
            let mut members = Vec::new();
            let start = entries.len();
            let plan = self.prepare_trash_group(run, options);
            // Such reads are kept, which is no error unless this run was asked for.
            let uncounted = options.run.is_none()
                && self
                    .selected_live_generation(OutputGroup::Quant, run)?
                    .is_none();
            for candidate in candidates {
                let result = plan
                    .as_ref()
                    .map_err(|error| format!("{error:#}"))
                    .and_then(|plan| {
                        self.prepare_trash_descriptor(&candidate, plan, &root, &multiplicity)
                            .map_err(|error| format!("{error:#}"))
                    });
                let entry = match result {
                    Ok(value) => {
                        let entry = value.entry("LIVE", "trash");
                        members.push((candidate.order, value));
                        entry
                    }
                    Err(reason) => {
                        if !uncounted {
                            let path = &candidate.record.path;
                            report.errors.push(format!("{path}: {reason}"));
                        }
                        FileCleanupEntry {
                            trash_id: None,
                            operation_id: None,
                            run: run.into(),
                            path: candidate.record.path.clone(),
                            state: "LIVE".into(),
                            action: "held".into(),
                            bytes: candidate.record.bytes,
                            reason: Some(reason),
                        }
                    }
                };
                entries.push((candidate.order, entry));
            }
            if members.is_empty() {
                continue;
            }
            let plan = plan?;
            if let Err(error) = self.verify_cleanup_group(&plan, &mut members) {
                let reason = format!("{error:#}");
                report.errors.push(format!("{run}: {reason}"));
                for (_, entry) in &mut entries[start..] {
                    entry.action = "held".into();
                    entry.reason = Some(reason.clone());
                }
            } else if entries.len() - start != members.len() {
                for (_, entry) in &mut entries[start..] {
                    if entry.action == "trash" {
                        entry.action = "held_run_group".into();
                    }
                }
            } else {
                prepared.extend(members);
            }
        }
        entries.sort_unstable_by_key(|(order, _)| *order);
        prepared.sort_unstable_by_key(|(order, _)| *order);
        report
            .entries
            .extend(entries.into_iter().map(|(_, entry)| entry));
        Ok(prepared.into_iter().map(|(_, value)| value).collect())
    }

    fn verify_cleanup_group(
        &self,
        plan: &CleanupRun,
        members: &mut [(usize, Descriptor)],
    ) -> Result<()> {
        let selection = &plan.selection;
        let checks = self.ownership_fence(None);
        if !self.verify_seal(&selection.seal, &checks)? {
            bail!("count generation failed cleanup verification");
        }
        let mut producers = BTreeMap::<_, Vec<_>>::new();
        if let Some(binding) = selection.binding()
            && members.iter().any(|(_, value)| value.binding.is_some())
        {
            self.verify_input_binding(binding, &checks)?;
        }
        for (_, value) in members.iter_mut() {
            check_consumer(
                value,
                &selection.seal,
                &plan.seal,
                selection.binding.as_ref(),
            )?;
            if let Some(id) = value.producer.clone() {
                producers.entry(id).or_default().push(value);
            }
        }
        for (id, members) in producers {
            let producer = self
                .live_committed_seal(&id)?
                .context("cleanup producer is not a live committed generation")?;
            if !self.verify_seal(&producer, &checks)? {
                bail!("cleanup producer failed verification");
            }
            let sha256 = seal_digest(&producer)?;
            let records = self.registered_outputs(&producer, &checks)?;
            for value in members {
                value.producer_seal = Some(sha256.clone());
                check_producer(value, &producer, &sha256, &records)?;
            }
        }
        for (_, value) in members.iter() {
            // Confirm the registration still resolves to the name included in
            // the exclusivity check before authorizing a move from that name.
            if canonical_missing_path(Path::new(&value.source.path))?
                != Path::new(&value.canonical_source)
            {
                return Err(Condition::InputChanged
                    .with_message("cleanup source alias changed during planning"));
            }
            value.source.require_current(
                &checks,
                "cleanup requires a matching SHA-256 input registration",
            )?;
        }
        for family in [ArtifactKind::RAW_FASTQS, ArtifactKind::TRIMMED_FASTQS] {
            let matches =
                |file: &&ManifestArtifact| family.iter().any(|kind| kind.as_str() == file.kind);
            let mut actual = members
                .iter()
                .map(|(_, value)| &value.source)
                .filter(matches)
                .collect::<Vec<_>>();
            if actual.is_empty() {
                continue;
            }
            let mut expected = selection
                .inputs()
                .iter()
                .filter(matches)
                .collect::<Vec<_>>();
            expected.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
            actual.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
            if expected != actual {
                bail!(
                    "registered FASTQs are not the complete original/trimmed input group consumed by the selected counts"
                );
            }
        }
        Ok(())
    }

    pub(super) fn verify_trash_catalog<'a>(
        &self,
        mut values: impl Iterator<Item = &'a Descriptor>,
    ) -> Result<()> {
        let Some(first) = values.next() else {
            return Ok(());
        };
        let root = self.canonical_project_root()?;
        let mut consumers = BTreeMap::<_, BTreeMap<_, Vec<_>>>::new();
        let mut producers = BTreeMap::<_, Vec<_>>::new();
        for value in std::iter::once(first).chain(values) {
            self.validate_trash_descriptor(value, &root)?;
            if value.producer.is_some() != value.producer_seal.is_some() {
                bail!("incomplete file cleanup producer proof");
            }
            let binding = value
                .binding
                .as_deref()
                .filter(|_| fastq(value.record.kind));
            consumers
                .entry(value.consumer.as_str())
                .or_default()
                .entry(binding)
                .or_default()
                .push(value);
            if let Some(id) = &value.producer {
                producers.entry(id).or_default().push(value);
            }
        }
        for (id, bindings) in consumers {
            let consumer = self
                .committed_seal(id)?
                .context("file cleanup count consumer is missing")?;
            if !self.lineage_matches_catalog(&consumer)? {
                return Err(Condition::InputChanged
                    .with_message("file cleanup count consumer lineage changed"));
            }
            let sha256 = seal_digest(&consumer)?;
            for (id, members) in bindings {
                let binding = id
                    .map(|id| {
                        self.read_binding_receipt(id)?
                            .context("file cleanup input binding is missing")
                    })
                    .transpose()?;
                for value in members {
                    check_consumer(value, &consumer, &sha256, binding.as_ref())?;
                }
                if let Some(binding) = binding {
                    self.verify_input_binding_catalog(&binding.binding, &consumer.head)?;
                }
            }
        }
        let checks = self.ownership_fence(None);
        for (id, members) in producers {
            let producer = self
                .committed_seal(id)?
                .context("file cleanup producer is missing")?;
            if !self.lineage_matches_catalog(&producer)? {
                bail!("file cleanup producer lineage changed");
            }
            let sha256 = seal_digest(&producer)?;
            let records = self.registered_outputs(&producer, &checks)?;
            for value in members {
                check_producer(value, &producer, &sha256, &records)?;
            }
        }
        Ok(())
    }

    fn validate_trash_descriptor(&self, value: &Descriptor, root: &Path) -> Result<()> {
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
            || !source.starts_with(root)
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
        if value.producer.is_none() && source.starts_with(root.join(".rnaa_generations")) {
            bail!("managed cleanup file has no sealed producer");
        }
        Ok(())
    }
    fn prepare_trash_group(&self, run: &str, options: &FileCleanupOptions) -> Result<CleanupRun> {
        let current = self
            .get_run_for_ingest(run)?
            .context("cleanup run is missing")?;
        let selection = self
            .selected_live_generation(OutputGroup::Quant, run)?
            .context("cleanup requires a committed native count result")?;
        let manifest = quant_manifest_digest(&selection.seal)
            .context("count result lacks a sealed manifest")?
            .to_owned();
        let created = now_ms()?;
        Ok(CleanupRun {
            operation: uuid::Uuid::new_v4().to_string(),
            mode: options.mode,
            layout: current.library_layout,
            source_selection: digest(serde_json::to_vec(&current.remote_files)?),
            seal: seal_digest(&selection.seal)?,
            manifest,
            selection,
            created,
            expiry: trash_deadline_ms(created, options.trash_days)?,
        })
    }

    fn prepare_trash_descriptor(
        &self,
        candidate: &Candidate<'_>,
        plan: &CleanupRun,
        root: &Path,
        multiplicity: &BTreeMap<PathBuf, usize>,
    ) -> Result<Descriptor> {
        let record = candidate.record;
        let canonical = &candidate.canonical;
        if multiplicity.get(canonical) != Some(&1) {
            bail!("source has multiple active registrations; ownership is not exclusive");
        }
        let metadata = fs::symlink_metadata(canonical)?;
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
        if source.checksum_type != "sha256" {
            bail!("cleanup requires a matching SHA-256 input registration");
        }
        let consumer = &plan.selection.seal;
        let (binding, binding_sha256) = if fastq(record.kind) && !consumer.inputs.contains(&source)
        {
            let receipt = plan
                .selection
                .binding
                .as_ref()
                .context("cleanup input is absent from count provenance")?;
            if !receipt.binding.inputs.contains(&source) {
                bail!("cleanup input is absent from the selected count binding");
            }
            (
                Some(receipt.binding.binding_id.clone()),
                Some(receipt.sha256.clone()),
            )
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
        let value = Descriptor {
            schema_version: 1,
            trash_id: uuid::Uuid::new_v4().to_string(),
            operation_id: plan.operation.clone(),
            project_id: self.project_id().into(),
            run: consumer.head.subject.clone(),
            layout: plan.layout,
            source_selection: plan.source_selection.clone(),
            record: record.clone(),
            source,
            canonical_source: canonical
                .to_str()
                .context("cleanup source path is not UTF-8")?
                .into(),
            producer: owners.into_iter().next(),
            producer_seal: None,
            consumer: consumer.head.generation_id.clone(),
            consumer_seal: plan.seal.clone(),
            consumer_manifest: plan.manifest.clone(),
            binding,
            binding_sha256,
            mode: plan.mode,
            created_at_ms: plan.created,
            purge_after_ms: plan.expiry,
        };
        self.validate_trash_descriptor(&value, root)?;
        Ok(value)
    }
    pub(in crate::generations) fn file_trash_pruning_authorized(
        &self,
        producer: &Seal,
        file: &ManifestArtifact,
    ) -> Result<bool> {
        for row in self.file_trash_rows(ReceiptScope::Source(&file.path))? {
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
            .file_trash_rows(ReceiptScope::Run(run))?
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
            .file_trash_rows(ReceiptScope::All)?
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

fn check_consumer(
    value: &Descriptor,
    consumer: &Seal,
    sha256: &str,
    binding: Option<&BindingReceipt>,
) -> Result<()> {
    if consumer.head.generation_id != value.consumer
        || !consumer.proves_quant_manifest(&value.run, &value.consumer_manifest)
        || sha256 != value.consumer_seal
    {
        return Err(
            Condition::InputChanged.with_message("file cleanup count consumer proof changed")
        );
    }
    if fastq(value.record.kind) {
        if let Some(id) = &value.binding {
            let receipt = binding.context("file cleanup input binding is missing")?;
            if receipt.binding.binding_id != *id
                || receipt.binding.generation_id != value.consumer
                || Some(receipt.sha256.as_str()) != value.binding_sha256.as_deref()
                || !receipt.binding.inputs.contains(&value.source)
            {
                bail!("file cleanup binding differs from consumed inputs");
            }
        } else if value.binding_sha256.is_some() || !consumer.inputs.contains(&value.source) {
            bail!("file cleanup lacks exact count input evidence");
        }
        return Ok(());
    }
    if value.record.kind != ArtifactKind::Sra
        || value.binding.is_some()
        || value.binding_sha256.is_some()
    {
        bail!("archive cleanup requires verified counts and separate archive ownership");
    }
    for input in &consumer.inputs {
        if canonical_missing_path(Path::new(&input.path))? == Path::new(&value.canonical_source) {
            bail!("archive cleanup cannot remove a direct count input");
        }
    }
    Ok(())
}

fn check_producer(
    value: &Descriptor,
    producer: &Seal,
    sha256: &str,
    records: &[ArtifactRecord],
) -> Result<()> {
    let group = producer.head.output_group;
    let allowed = if value.record.kind == ArtifactKind::Sra {
        group == OutputGroup::Download
    } else {
        super::super::prunable_fastq(group, value.source.kind.as_str())
    };
    if !allowed
        || producer.head.subject != value.run
        || Some(sha256) != value.producer_seal.as_deref()
    {
        bail!("file cleanup producer differs from sealed input ownership");
    }
    let source = value.source.at_path(Path::new(&value.canonical_source));
    if !records
        .iter()
        .any(|record| record.kind == value.record.kind && record.matches_witness(&source))
    {
        return Err(Condition::InputChanged
            .with_message("file cleanup producer kind or registration changed"));
    }
    Ok(())
}
