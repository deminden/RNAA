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
        let mut evidence = db.retained_input_evidence(&head.subject, Some(self))?;
        // Reads that never were files need no record of their removal.
        let manifest = quant_manifest_digest(&self.seal).context("the counts have no manifest")?;
        for input in self.inputs() {
            if db.streamed_input(input)? {
                evidence.push(RetainedInput {
                    generation_sha256: manifest.into(),
                    artifact: input.clone(),
                });
            }
        }
        Ok((self.binding(), evidence))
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
            binding: Some(receipt),
        }) = selected
        {
            let manifest =
                quant_manifest_digest(seal).context("binding consumer lacks a quant manifest")?;
            for input in self.verify_retained_input_records(run, &evidence, &trashed)? {
                if receipt.binding.inputs.contains(&input) {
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
            WHERE producer_generation_id=?1 AND path=?2
            AND (?3 IS NULL OR quant_manifest_sha256=?3)",
            params![producer.generation_id, artifact.path, required_manifest],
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
            if serde_json::from_str::<ManifestArtifact>(&json)? != *artifact {
                continue;
            }
            let Some((receipt, consumer)) = self.read_optional(
                "SELECT b.binding_id,b.binding_json,b.binding_sha256,b.generation_id,b.attempt_id,
                        g.output_group,g.subject,g.inventory_json
                 FROM generation_input_bindings b
                 LEFT JOIN artifact_generations g ON g.generation_id=b.generation_id
                   AND g.project_id=b.project_id AND g.state='COMMITTED'
                 WHERE b.project_id=?1 AND b.binding_id=?2",
                params![self.project_id(), id],
                |row| {
                    let receipt = self.decode_binding_receipt(row)?;
                    let group = self
                        .inspection_optional_str(row, 5)?
                        .context("input binding consumer is not committed")?;
                    let consumer = self.validate_seal(
                        &receipt.binding.generation_id,
                        group.parse()?,
                        self.inspection_str(row, 6)?,
                        self.inspection_optional_str(row, 7)?,
                    )?;
                    Ok((receipt, consumer))
                },
            )?
            else {
                continue;
            };
            let binding = &receipt.binding;
            self.verify_input_binding_catalog(binding, &consumer.head)?;
            if receipt.sha256 == sha
                && consumer.proves_quant_manifest(&producer.subject, &manifest)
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
        let producers: Vec<_> = self.read_cached_rows(
            "SELECT g.generation_id,g.output_group,g.subject,g.inventory_json FROM generation_files f
             JOIN artifact_generations g ON g.generation_id=f.generation_id
             WHERE g.project_id=?1 AND g.subject=?2 AND g.state='COMMITTED'
             AND f.path=?3 AND f.sha256=?4 AND f.bytes=?5
             AND EXISTS (SELECT 1 FROM generation_binding_pruning p
                 WHERE p.producer_generation_id=g.generation_id AND p.path=f.path
                 AND p.quant_manifest_sha256=?6)",
            params![
                self.project_id(),
                run,
                artifact.path,
                artifact.checksum,
                i64::try_from(artifact.bytes)?,
                manifest
            ],
            |row| Ok(self.decode_seal_row(row)?.head),
        )?;
        for producer in producers {
            if self.binding_pruning_authorized(&producer, artifact, Some(manifest))? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
