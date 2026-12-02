use super::*;
use crate::{db::Connection, error::Condition};
use std::collections::BTreeMap;

impl Database {
    /// Verify the selected count generation and authorize its FASTQ removals
    /// together. Each result indicates whether the input was physically present.
    pub fn authorize_fastq_retention(
        &self,
        run: &str,
        selected: &[ManifestArtifact],
        bind_request: impl FnOnce(&str) -> Result<()>,
    ) -> Result<Vec<bool>> {
        self.with_verified_selection(
            None,
            || self.selected_live_generation(OutputGroup::Quant, run),
            &Fence::never(),
            |selection, _, checks| {
                let consumer = &selection.seal;
                let manifest = quant_manifest_digest(consumer)
                    .context("retention requires a sealed quantification manifest")?;
                let inputs = selection.inputs();
                bind_request(manifest)?;
                let store = self.canonical_project_root()?.join(".rnaa_generations");
                let mut producers = BTreeMap::<&str, Vec<&ManifestArtifact>>::new();
                let mut checked = Vec::with_capacity(selected.len());
                let mut absence = None;
                for artifact in selected {
                    checks.poll()?;
                    if !artifact.is_trimmed_fastq() && !artifact.is_raw_fastq() {
                        return Err(Condition::InvalidInput.with_message("only FASTQ artifacts can be pruned"));
                    }
                    if !inputs.contains(artifact) {
                        return Err(Condition::InputChanged.with_message(format_args!(
                            "retention input is absent from selected count provenance: {}", artifact.path
                        )));
                    }
                    let path = Path::new(&artifact.path);
                    let present = artifact.matches_file_checked(checks)?;
                    if !present {
                        let exists = path.try_exists()?;
                        if absence.is_none() && !exists {
                            absence = Some(self.retained_input_evidence(run, Some(selection))?);
                        }
                        if exists || !absence.as_ref().is_some_and(|evidence| {
                            evidence.iter().any(|item| item.generation_sha256 == manifest && item.artifact == *artifact)
                        }) {
                            return Err(Condition::InputChanged.with_message(format_args!(
                                "retention input changed or disappeared without evidence: {}", artifact.path
                            )));
                        }
                    }
                    let id = if let Ok(relative) = path.strip_prefix(&store) {
                        let id = relative
                            .components()
                            .next()
                            .and_then(|part| part.as_os_str().to_str())
                            .context("generation input has no ID")?;
                        producers.entry(id).or_default().push(artifact);
                        Some(id)
                    } else {
                        None
                    };
                    checked.push((artifact, id, present));
                }
                for (id, inputs) in producers {
                    self.verify_retention_producer(run, id, &inputs, checks)?;
                }
                checks.check_now()?;
                self.atomic(|db| {
                    if db.selected_generation(OutputGroup::Quant, run)?.is_none_or(|current| {
                        current.head() != selection.head() || current.binding != selection.binding
                    })
                    {
                        return Err(Condition::InputChanged.with_message("quantification or its input binding changed before retention authorization"));
                    }
                    db.write(|conn| {
                        for (artifact, producer, _) in &checked {
                            db.insert_retained_input(conn, run, manifest, artifact)?;
                            if let Some(producer) = producer {
                                db.record_pruning(conn, producer, selection, manifest, artifact)?;
                            }
                        }
                        Ok(())
                    })
                })?;
                Ok(checked.into_iter().map(|(_, _, present)| present).collect())
            },
        )?
        .ok_or_else(|| {
            Condition::InputChanged
                .with_message("refusing retention against an invalid quantification generation")
        })
    }

    fn verify_retention_producer(
        &self,
        run: &str,
        id: &str,
        inputs: &[&ManifestArtifact],
        checks: &Fence<'_>,
    ) -> Result<()> {
        let producer = self.live_committed_seal(id)?.ok_or_else(|| {
            Condition::InputChanged
                .with_message("retention producer is not a live committed generation")
        })?;
        let records = self.committed_registry(id)?;
        if producer.head.subject != run
            || inputs.iter().any(|artifact| {
                !super::inventory::file_by_path(&producer.files, &artifact.path)
                    .is_some_and(|file| file.same_content(artifact))
                    || self.producer_fastq(&producer, artifact, &records).as_ref() != Some(artifact)
            })
            || !self.verify_seal(&producer, checks)?
        {
            return Err(Condition::InputChanged
                .with_message("retention does not match a verified FASTQ producer"));
        }
        Ok(())
    }

    fn record_pruning(
        &self,
        connection: &Connection,
        producer: &str,
        selection: &SelectedGeneration,
        manifest: &str,
        artifact: &ManifestArtifact,
    ) -> Result<()> {
        let consumer = &selection.seal;
        if consumer.inputs.contains(artifact) {
            connection.execute_cached(
                "INSERT INTO generation_pruned_files(project_id, run_accession, producer_generation_id,
                    consumer_generation_id, quant_manifest_sha256, path, artifact_json, recorded_at)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8) ON CONFLICT DO NOTHING",
                params![self.project_id(), consumer.head.subject, producer, consumer.head.generation_id, manifest,
                    artifact.path, serde_json::to_string(artifact)?, now_rfc3339()],
            )?;
        } else {
            let receipt = selection
                .binding
                .as_ref()
                .context("retention lacks its input binding")?;
            connection.execute_cached(
                "INSERT INTO generation_binding_pruning(producer_generation_id,path,binding_id,binding_sha256,quant_manifest_sha256,artifact_json)
                 VALUES (?1,?2,?3,?4,?5,?6) ON CONFLICT DO NOTHING",
                params![producer, artifact.path, receipt.binding.binding_id, receipt.sha256, manifest, serde_json::to_string(artifact)?],
            )?;
        }
        Ok(())
    }

    #[cfg(test)]
    pub(super) fn record_fastq_retention(
        &self,
        run: &str,
        manifest: &str,
        artifact: &ManifestArtifact,
    ) -> Result<bool> {
        let present =
            self.authorize_fastq_retention(run, std::slice::from_ref(artifact), |selected| {
                if selected != manifest {
                    return Err(Condition::InputChanged.with_message(
                        "retention does not match the consuming quantification generation",
                    ));
                }
                Ok(())
            })?;
        Ok(present[0])
    }
}
