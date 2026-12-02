//! Shared registry retirement for fresh publication and historical selection.
use super::{
    GenerationHead, GenerationInputBinding, OutputGroup, Seal, SelectedGeneration,
    inventory::PayloadInventory,
};
use crate::{ArtifactRecord, Database, Fence, ManifestArtifact, error::Condition};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use std::path::Path;

pub(super) const COMMITTED_GENERATION_DOCUMENTS: &str =
    "SELECT generation_id, output_group, subject, inventory_json, artifacts_json
     FROM artifact_generations
     WHERE project_id=?1 AND generation_id=?2 AND state='COMMITTED'";

impl SelectedGeneration {
    /// Read the original committed registrations, including shared ownership.
    pub fn output_records(&self, db: &Database, fence: &Fence<'_>) -> Result<Vec<ArtifactRecord>> {
        db.registered_outputs(&self.seal, fence)
    }

    /// Read registered output witnesses for this seal without opening payload files.
    pub fn output_artifacts(
        &self,
        db: &Database,
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        db.registered_outputs(&self.seal, fence)
    }
}

impl Database {
    pub(super) fn committed_registry(&self, generation_id: &str) -> Result<Vec<ArtifactRecord>> {
        self.read_optional(
            "SELECT artifacts_json FROM artifact_generations
                 WHERE project_id=?1 AND generation_id=?2 AND state='COMMITTED'",
            params![self.project_id(), generation_id],
            |row| Ok(serde_json::from_str(self.inspection_str(row, 0)?)?),
        )?
        .context("committed generation registry is missing")
    }

    /// Typed original output witnesses, including intentionally pruned FASTQs.
    /// This validates catalog membership; verify_generation_head checks payloads.
    pub fn generation_output_artifacts(
        &self,
        head: &GenerationHead,
    ) -> Result<Vec<ManifestArtifact>> {
        let (observed, outputs) = self
            .committed_generation_outputs(&head.generation_id)?
            .context("output generation is not committed")?;
        if observed != *head {
            bail!("output generation does not match its sealed head");
        }
        Ok(outputs)
    }

    /// Read a committed generation and its registered output witnesses in one snapshot.
    pub fn committed_generation_outputs(
        &self,
        generation_id: &str,
    ) -> Result<Option<(GenerationHead, Vec<ManifestArtifact>)>> {
        self.registered_output_snapshot(
            COMMITTED_GENERATION_DOCUMENTS,
            params![self.project_id(), generation_id],
        )
    }

    pub(super) fn registered_output_snapshot(
        &self,
        sql: &str,
        params: impl rusqlite::Params,
    ) -> Result<Option<(GenerationHead, Vec<ManifestArtifact>)>> {
        self.read_optional(sql, params, |row| {
            let seal = self.decode_seal_row(row)?;
            let artifacts = self.decode_registered_outputs(
                &seal,
                self.inspection_str(row, 4)?,
                &Fence::never(),
            )?;
            Ok((seal.head, artifacts.into_iter().map(Into::into).collect()))
        })
    }

    /// Verify the complete payload and read its registered outputs under one pin.
    pub fn verified_generation_outputs(
        &self,
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<Option<Vec<ManifestArtifact>>> {
        self.with_verified_generation(head, fence, |seal, _, checks| {
            self.registered_outputs(seal, checks)
        })
    }

    pub(super) fn registered_outputs<T: From<ArtifactRecord>>(
        &self,
        seal: &Seal,
        fence: &Fence<'_>,
    ) -> Result<Vec<T>> {
        fence.poll()?;
        let records = self.committed_registry(&seal.head.generation_id)?;
        Ok(self
            .validated_registry(seal, records, fence)?
            .into_iter()
            .map(T::from)
            .collect())
    }

    pub(crate) fn decode_registered_outputs(
        &self,
        seal: &Seal,
        json: &str,
        fence: &Fence<'_>,
    ) -> Result<Vec<ArtifactRecord>> {
        fence.poll()?;
        self.validated_registry(seal, serde_json::from_str(json)?, fence)
    }

    fn validated_registry(
        &self,
        seal: &Seal,
        records: Vec<ArtifactRecord>,
        fence: &Fence<'_>,
    ) -> Result<Vec<ArtifactRecord>> {
        if self.mismatched_output(seal, &records, fence)?.is_some() {
            return Err(Condition::InputChanged
                .with_message("output registration differs from its immutable inventory"));
        }
        Ok(records)
    }

    pub(super) fn mismatched_output<'a>(
        &self,
        seal: &Seal,
        records: &'a [ArtifactRecord],
        fence: &Fence<'_>,
    ) -> Result<Option<&'a ArtifactRecord>> {
        let run = seal.head.run_accession();
        let mut files = PayloadInventory::new(&seal.files);
        for record in records {
            fence.poll()?;
            let Some(file) = files.observe(Path::new(&record.path)) else {
                return Ok(Some(record));
            };
            if record.project_id != self.project_id()
                || record.run_accession.as_deref() != run
                || !record.matches_witness(file)
            {
                return Ok(Some(record));
            }
        }
        Ok(None)
    }

    /// Install a sealed producer's registry, head and optional input binding.
    /// The caller holds the publication or selection transaction.
    pub(super) fn install_generation_selection(
        &self,
        head: &GenerationHead,
        records: &[ArtifactRecord],
        binding: Option<&GenerationInputBinding>,
    ) -> Result<()> {
        self.retire_generation_artifacts(head.output_group, &head.subject, records)?;
        self.record_artifacts(records)?;
        self.write(|conn| {
            conn.execute("INSERT INTO generation_heads(project_id,output_group,subject,generation_id) VALUES (?1,?2,?3,?4)
                ON CONFLICT(project_id,output_group,subject) DO UPDATE SET generation_id=excluded.generation_id",
                params![self.project_id(),head.output_group.as_str(),head.subject,head.generation_id])?;
            conn.execute("DELETE FROM generation_binding_heads WHERE project_id=?1 AND output_group=?2 AND subject=?3",
                params![self.project_id(),head.output_group.as_str(),head.subject])?;
            if let Some(binding) = binding {
                if self.job.as_ref().map(|job| job.attempt_id.as_str()) != Some(binding.attempt_id.as_str())
                    || binding.generation_id != head.generation_id { bail!("input binding does not belong to its reuse attempt"); }
                let json = serde_json::to_string(binding)?;
                conn.execute("INSERT INTO generation_input_bindings(binding_id,project_id,generation_id,attempt_id,binding_sha256,binding_json)
                    VALUES (?1,?2,?3,?4,?5,?6)",params![binding.binding_id,self.project_id(),binding.generation_id,binding.attempt_id,crate::util::sha256_hex(&json),json])?;
                conn.execute("INSERT INTO generation_binding_heads(project_id,output_group,subject,binding_id) VALUES (?1,?2,?3,?4)",
                    params![self.project_id(),head.output_group.as_str(),head.subject,binding.binding_id])?;
            }
            Ok(())
        })
    }

    fn retire_generation_artifacts(
        &self,
        group: OutputGroup,
        subject: &str,
        next: &[ArtifactRecord],
    ) -> Result<()> {
        let mut paths = Vec::new();
        if group == OutputGroup::Download && next.iter().any(|record| record.kind.is_raw_fastq()) {
            // A direct FASTQ producer supersedes extracted reads in the active
            // registry. Keep the immutable head/payload for historical reuse.
            paths.extend(
                self.selected_registrations(OutputGroup::Extract, subject)?
                    .unwrap_or_default(),
            );
        }
        if let Some(previous) = self.selected_registrations(group, subject)? {
            paths.extend(previous);
        } else if group == OutputGroup::Download {
            paths.extend(self.registered_raw_inputs(subject)?);
        }
        if paths.is_empty() {
            return Ok(());
        }
        self.write(|conn| {
            for batch in paths.chunks(1024) {
                conn.execute(
                    "DELETE FROM artifacts WHERE project_id=?1
                   AND path IN (SELECT value FROM json_each(?2))",
                    params![self.project_id(), serde_json::to_string(batch)?],
                )?;
            }
            Ok(())
        })
    }

    fn selected_registrations(
        &self,
        group: OutputGroup,
        subject: &str,
    ) -> Result<Option<Vec<String>>> {
        self.read_optional(
            "SELECT g.artifacts_json FROM artifact_generations g JOIN generation_heads h
                   ON h.generation_id = g.generation_id
                 WHERE h.project_id=?1 AND h.output_group=?2 AND h.subject=?3 AND g.state='COMMITTED'",
            params![self.project_id(), group.as_str(), subject],
            |row| {
                let records: Vec<ArtifactRecord> = serde_json::from_str(self.inspection_str(row, 0)?)?;
                Ok(records.into_iter().map(|record| record.path).collect())
            },
        )
    }

    fn registered_raw_inputs(&self, run: &str) -> Result<Vec<String>> {
        self.read_cached_rows(
            "SELECT path FROM artifacts WHERE project_id=?1 AND run_accession=?2
             AND kind IN ('FASTQ_R1', 'FASTQ_R2', 'FASTQ_SINGLE', 'SRA')",
            params![self.project_id(), run],
            |row| Ok(row.get(0)?),
        )
    }
}
