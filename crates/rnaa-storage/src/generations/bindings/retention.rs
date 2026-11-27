//! Retention evidence for inputs adopted by a later reuse attempt.
use super::*;
use crate::{fingerprint::RetainedInput, generations::quant_manifest_digest};

impl SelectedGeneration {
    /// Preserve strict original-manifest receipts while allowing a verified
    /// binding to refer to inputs pruned by another committed count result.
    /// The binding and the consumer seal come from the same selection.
    pub fn quant_input_evidence(
        &self,
        db: &Database,
    ) -> Result<(Option<&GenerationInputBinding>, Vec<RetainedInput>)> {
        let head = self.head();
        anyhow::ensure!(
            head.output_group == OutputGroup::Quant,
            "expected a quantification selection"
        );
        let evidence = db.retained_input_evidence(&head.subject, Some(self))?;
        Ok((self.binding.as_ref(), evidence))
    }
}

impl Database {
    pub(crate) fn retained_input_evidence(
        &self,
        run: &str,
        selected: Option<&SelectedGeneration>,
    ) -> Result<Vec<RetainedInput>> {
        let mut evidence = self.permanent_retained_inputs(run)?;
        let trashed = self.file_trash_retained_inputs(run)?;
        let mut adopted = Vec::new();
        if let Some(SelectedGeneration {
            seal,
            binding: Some(binding),
        }) = selected
        {
            let manifest =
                quant_manifest_digest(seal).context("binding consumer lacks a quant manifest")?;
            for input in self.verify_retained_input_records(run, &evidence, &trashed)? {
                if binding.inputs.contains(&input) {
                    adopted.push(RetainedInput {
                        generation_sha256: manifest.into(),
                        artifact: input,
                    });
                }
            }
        }
        for item in trashed.into_iter().chain(adopted) {
            if !evidence.contains(&item) {
                evidence.push(item);
            }
        }
        Ok(evidence)
    }

    pub(in crate::generations) fn binding_pruning_authorized(
        &self,
        producer: &GenerationHead,
        artifact: &ManifestArtifact,
        required_manifest: Option<&str>,
    ) -> Result<bool> {
        let receipts: Vec<_> = self.read_cached_rows(
            "SELECT binding_id,binding_sha256,quant_manifest_sha256,artifact_json FROM generation_binding_pruning
            WHERE producer_generation_id=?1 AND path=?2",
            params![producer.generation_id, artifact.path],
            |row| {
                Ok((
                    row.get::<_, String>(0)?,
                    row.get::<_, String>(1)?,
                    row.get::<_, String>(2)?,
                    row.get::<_, String>(3)?,
                ))
            },
        )?;
        for (id, sha, manifest, json) in receipts {
            if required_manifest.is_some_and(|required| required != manifest) {
                continue;
            }
            if serde_json::from_str::<ManifestArtifact>(&json)? != *artifact {
                continue;
            }
            let Some(binding) = self.read_binding_receipt(&id)? else {
                continue;
            };
            let consumer = self.binding_consumer(&binding)?;
            if binding.digest()? == sha
                && consumer.head.output_group == OutputGroup::Quant
                && consumer.head.subject == producer.subject
                && quant_manifest_digest(&consumer) == Some(manifest.as_str())
                && binding.inputs.contains(artifact)
                && binding.dependencies.iter().any(|dependency| {
                    dependency.producer_generation_id == producer.generation_id
                        && dependency.input == *artifact
                })
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub(in crate::generations) fn binding_retention_verified(
        &self,
        run: &str,
        manifest: &str,
        artifact: &ManifestArtifact,
    ) -> Result<bool> {
        let owners: Vec<_> = self.read_cached_rows(
            "SELECT g.generation_id FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id
            WHERE g.project_id=?1 AND g.subject=?2 AND g.state='COMMITTED' AND f.path=?3 AND f.sha256=?4 AND f.bytes=?5",
            params![self.project_id(), run, artifact.path, artifact.checksum, i64::try_from(artifact.bytes)?],
            |row| Ok(row.get::<_, String>(0)?),
        )?;
        for id in owners {
            let producer = self
                .committed_generation_head(&id)?
                .context("retained binding producer disappeared")?;
            if self.binding_pruning_authorized(&producer, artifact, Some(manifest))? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
