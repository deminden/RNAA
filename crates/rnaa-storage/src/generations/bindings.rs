//! Immutable use-time bindings for scientifically identical files at new paths.
mod retention;
use super::lineage::seal_digest;
use super::{GenerationDependency, GenerationHead, OutputGroup, Seal, VerifiedGenerationReuse};
use crate::{
    ArtifactKind, Database, Fence, ManifestArtifact, error::Condition, fingerprint::InputIdentity,
};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    borrow::Borrow,
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GenerationInputBinding {
    pub schema_version: u32,
    pub binding_id: String,
    pub generation_id: String,
    pub request_sha256: String,
    pub attempt_id: String,
    pub inputs: Vec<ManifestArtifact>,
    pub dependencies: Vec<GenerationDependency>,
}
impl GenerationInputBinding {
    pub(in crate::generations) fn digest(&self) -> Result<String> {
        Ok(hex::encode(Sha256::digest(serde_json::to_vec(self)?)))
    }
}

/// A selected generation and any current input binding read from the same catalog row.
pub struct SelectedGeneration {
    pub(super) seal: Seal,
    pub(super) binding: Option<GenerationInputBinding>,
}

impl Borrow<Seal> for SelectedGeneration {
    fn borrow(&self) -> &Seal {
        &self.seal
    }
}

impl SelectedGeneration {
    pub fn head(&self) -> &GenerationHead {
        &self.seal.head
    }

    pub fn inputs(&self) -> &[ManifestArtifact] {
        self.binding
            .as_ref()
            .map_or(&self.seal.inputs, |binding| &binding.inputs)
    }

    /// The producer's own input witnesses for recording its original provenance.
    pub fn into_original_inputs(self) -> Vec<ManifestArtifact> {
        self.seal.inputs
    }

    pub fn into_head_and_binding(self) -> (GenerationHead, Option<GenerationInputBinding>) {
        (self.seal.head, self.binding)
    }
}

impl Database {
    /// Bind current physical witnesses to an old request without editing its
    /// original manifest. Exact semantic identities and verified owners are required.
    pub fn bind_generation_reuse(
        &self,
        mut reuse: VerifiedGenerationReuse,
        inputs: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<VerifiedGenerationReuse> {
        fence.poll()?;
        self.check_job()?;
        let head = reuse.head();
        let binding = GenerationInputBinding {
            schema_version: 1,
            binding_id: uuid::Uuid::new_v4().to_string(),
            generation_id: head.generation_id.clone(),
            request_sha256: head.request_sha256.clone(),
            attempt_id: self
                .job
                .as_ref()
                .context("input binding requires an owned attempt")?
                .attempt_id
                .clone(),
            inputs: inputs.to_vec(),
            dependencies: self.resolve_generation_dependencies(inputs, &head.payload_path)?,
        };
        self.verify_input_binding(&binding, fence)?;
        reuse.input_binding = Some(binding);
        Ok(reuse)
    }

    /// Rehash bound producer payloads and validate every missing-input receipt.
    /// Call outside writer transactions; catalog-only validation fences selection.
    pub fn verify_input_binding(
        &self,
        binding: &GenerationInputBinding,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let checks = self.ownership_fence(Some(fence));
        checks.poll()?;
        let _pin = if self.generation_maintenance {
            None
        } else {
            Some(super::pins::read_lock_checked(self.path(), &checks)?)
        };
        let head = self
            .committed_generation_head(&binding.generation_id)?
            .ok_or_else(|| Condition::InputChanged.with_message("binding consumer disappeared"))?;
        self.verify_input_binding_request(binding, &head)?;
        let mut producers = BTreeMap::<_, Vec<_>>::new();
        let mut bound = BTreeSet::new();
        for dependency in &binding.dependencies {
            producers
                .entry(&dependency.producer_generation_id)
                .or_default()
                .push(dependency);
            bound.insert((&dependency.input.kind, &dependency.input.path));
        }
        for (id, dependencies) in producers {
            let verified = self.with_verified_selection(
                None,
                || self.committed_seal(id),
                fence,
                |seal, present, checks| {
                    let digest = seal_digest(seal)?;
                    for dependency in dependencies {
                        checks.poll()?;
                        let input = &dependency.input;
                        if dependency.producer_seal_sha256 != digest
                            || !seal.files.iter().any(|file| file.same_file_identity(input))
                        {
                            return Err(Condition::InputChanged
                                .with_message("reuse input differs from its committed producer"));
                        }
                        // An absent sealed input passed the producer's pruning check.
                        // Authenticate it directly if it reappeared during verification.
                        if !present.iter().any(|file| file.same_file_identity(input))
                            && Path::new(&input.path).exists()
                            && !input.matches_file_checked(checks)?
                        {
                            return Err(Condition::InputChanged.with_message(format_args!(
                                "reuse input changed: {}",
                                input.path,
                            )));
                        }
                    }
                    Ok(())
                },
            )?;
            if verified.is_none() {
                return Err(Condition::InputChanged
                    .with_message("reuse input producer failed verification"));
            }
        }
        let mut retained = None;
        for input in &binding.inputs {
            if bound.contains(&(&input.kind, &input.path)) || input.matches_file_checked(&checks)? {
                continue;
            }
            if Path::new(&input.path).exists() {
                return Err(Condition::InputChanged
                    .with_message(format_args!("reuse input changed: {}", input.path)));
            }
            if !self.retained_input_matches(&head.subject, input, &mut retained)? {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "reuse input disappeared without producer/retention evidence: {}",
                    input.path
                )));
            }
        }
        checks.poll()
    }

    pub(super) fn verify_input_binding_catalog(
        &self,
        binding: &GenerationInputBinding,
        consumer: &GenerationHead,
    ) -> Result<()> {
        self.verify_input_binding_request(binding, consumer)?;
        self.verify_dependency_catalog(&binding.dependencies)
    }

    fn verify_input_binding_request(
        &self,
        binding: &GenerationInputBinding,
        consumer: &GenerationHead,
    ) -> Result<()> {
        let request = self
            .scientific_request(&binding.request_sha256)?
            .context("input binding lacks its full scientific request")?;
        let identities = InputIdentity::sorted(&binding.inputs);
        let mut expected = request.inputs.clone();
        expected.sort();
        let mut unique = BTreeSet::new();
        if binding.schema_version != 1
            || uuid::Uuid::parse_str(&binding.binding_id).is_err()
            || binding.generation_id != consumer.generation_id
            || binding.request_sha256 != consumer.request_sha256
            || request.stage != consumer.stage
            || !self.binding_request_inputs_match(
                binding,
                &identities,
                &expected,
                &request.stage,
            )?
            || binding.inputs.is_empty()
            || binding.inputs.iter().any(|input| {
                input.checksum_type != "sha256" || !unique.insert((&input.kind, &input.path))
            })
            || binding.dependencies.iter().any(|dependency| {
                !binding.inputs.contains(&dependency.input)
                    || dependency.producer_generation_id == binding.generation_id
            })
            || binding.inputs.iter().any(|input| {
                Path::new(&input.path)
                    .components()
                    .any(|part| part.as_os_str() == ".rnaa_generations")
                    && rnaa_runtime::exactly_one(
                        binding
                            .dependencies
                            .iter()
                            .filter(|dependency| dependency.input == *input),
                    )
                    .is_none()
            })
        {
            bail!("input binding differs from its committed scientific request");
        }
        Ok(())
    }

    fn binding_request_inputs_match(
        &self,
        binding: &GenerationInputBinding,
        actual: &[InputIdentity],
        expected: &[InputIdentity],
        stage: &str,
    ) -> Result<bool> {
        if actual == expected {
            return Ok(true);
        }
        // Extraction always feeds a private archive.sra to the decoder. A new
        // physical archive alias is equivalent only with the same exact bytes,
        // one SRA role, and the canonical name in the committed request.
        if stage == "extract" {
            let ([actual], [expected]) = (actual, expected) else {
                return Ok(false);
            };
            if actual.role != "SRA" || expected.role != "SRA" || expected.name != "archive.sra" {
                return Ok(false);
            }
            let mut normalized = actual.clone();
            normalized.name = "archive.sra".into();
            return Ok(&normalized == expected);
        }
        let raw = ArtifactKind::is_raw_fastq_name;
        let trimmed = ArtifactKind::is_trimmed_fastq_name;
        // A fit made from retained trimmed reads can omit originals from its
        // scientific key. Current originals remain retention/source observations
        // only when their entire identity equals that trimmed producer's inputs.
        if stage != "quant"
            || expected.iter().any(|input| raw(&input.role))
            || !expected.iter().any(|input| trimmed(&input.role))
        {
            return Ok(false);
        }
        if !actual.iter().filter(|input| !raw(&input.role)).eq(expected) {
            return Ok(false);
        }
        let mut owners = binding
            .dependencies
            .iter()
            .filter(|dependency| trimmed(&dependency.input.kind))
            .map(|dependency| &dependency.producer_generation_id);
        let Some(owner) = owners.next() else {
            return Ok(false);
        };
        if owners.any(|other| other != owner) {
            return Ok(false);
        }
        let producer = self
            .committed_seal(owner)?
            .context("trimmed input producer disappeared")?;
        if producer.head.output_group != OutputGroup::Preprocess {
            return Ok(false);
        }
        let originals =
            InputIdentity::sorted(producer.inputs.iter().filter(|input| raw(&input.kind)));
        Ok(!originals.is_empty()
            && originals
                .iter()
                .eq(actual.iter().filter(|input| raw(&input.role))))
    }

    pub fn generation_input_binding(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<GenerationInputBinding>> {
        Ok(self
            .read_selected_generation(group, subject, false)?
            .and_then(|selected| selected.binding))
    }

    pub fn generation_inputs(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<Vec<ManifestArtifact>>> {
        Ok(self
            .selected_generation(group, subject)?
            .map(|selected| selected.binding.map_or(selected.seal.inputs, |b| b.inputs)))
    }

    /// Read the current committed selection, including its catalog-validated
    /// binding if present. Payload verification remains a separate operation.
    pub fn selected_generation(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<SelectedGeneration>> {
        self.read_selected_generation(group, subject, true)
    }

    fn read_selected_generation(
        &self,
        group: OutputGroup,
        subject: &str,
        include_unbound: bool,
    ) -> Result<Option<SelectedGeneration>> {
        // Keep a binding without a matching head visible so it fails closed.
        let selected = self.read_optional(
            "SELECT b.binding_id,i.binding_json,i.binding_sha256,i.generation_id,i.attempt_id,
                    h.generation_id,g.inventory_json
             FROM (SELECT ?1 AS project_id, ?2 AS output_group, ?3 AS subject) AS requested
             LEFT JOIN generation_heads h USING (project_id,output_group,subject)
             LEFT JOIN generation_binding_heads b USING (project_id,output_group,subject)
             LEFT JOIN generation_input_bindings i
               ON i.project_id=b.project_id AND i.binding_id=b.binding_id
             LEFT JOIN artifact_generations g ON g.generation_id=h.generation_id
               AND g.project_id=h.project_id AND g.output_group=h.output_group
               AND g.subject=h.subject AND g.state='COMMITTED'
             WHERE b.binding_id IS NOT NULL OR (?4 AND h.generation_id IS NOT NULL)",
            params![self.project_id(), group.as_str(), subject, include_unbound],
            |row| {
                let binding = self
                    .inspection_optional_str(row, 0)?
                    .map(|_| self.decode_binding_receipt(row))
                    .transpose()?;
                let id = self.inspection_optional_str(row, 5)?;
                if let Some(binding) = &binding
                    && id != Some(binding.generation_id.as_str())
                {
                    bail!("selected input binding belongs to another generation");
                }
                let seal = self.validate_seal(
                    id.context("selected input generation is missing")?,
                    group,
                    subject,
                    self.inspection_optional_str(row, 6)?,
                )?;
                Ok(SelectedGeneration { seal, binding })
            },
        )?;
        if let Some(selected) = &selected
            && let Some(binding) = &selected.binding
        {
            self.verify_input_binding_catalog(binding, selected.head())?;
        }
        Ok(selected)
    }

    pub(super) fn read_binding_receipt(&self, id: &str) -> Result<Option<GenerationInputBinding>> {
        self.read_optional(
            "SELECT binding_id,binding_json,binding_sha256,generation_id,attempt_id
             FROM generation_input_bindings WHERE project_id=?1 AND binding_id=?2",
            params![self.project_id(), id],
            |row| self.decode_binding_receipt(row),
        )
    }

    fn decode_binding_receipt(&self, row: &rusqlite::Row<'_>) -> Result<GenerationInputBinding> {
        let json = self
            .inspection_optional_str(row, 1)?
            .context("input binding receipt is missing")?;
        let binding: GenerationInputBinding = serde_json::from_str(json)?;
        if binding.binding_id != self.inspection_str(row, 0)?
            || binding.generation_id != self.inspection_str(row, 3)?
            || binding.attempt_id != self.inspection_str(row, 4)?
            || binding.digest()? != self.inspection_str(row, 2)?
        {
            bail!("input binding failed its immutable receipt verification");
        }
        Ok(binding)
    }

    pub(super) fn binding_consumer(&self, binding: &GenerationInputBinding) -> Result<Seal> {
        let consumer = self
            .committed_seal(&binding.generation_id)?
            .context("input binding consumer is not committed")?;
        self.verify_input_binding_catalog(binding, &consumer.head)?;
        Ok(consumer)
    }
}
