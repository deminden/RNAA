//! Selected reference identity and stage-specific admission, independent of paths.
use crate::db::Connection;
use crate::{
    ArtifactKind, Database, Fence, ManifestArtifact, ProjectConfig, ReferenceBundle,
    error::Condition,
    fingerprint::{InputIdentity, StageRequest},
    generations::{GenerationHead, OutputGroup},
    util::now_rfc3339,
};
use anyhow::{Context, Result, bail};
use rusqlite::{OptionalExtension, params};
use serde::{Deserialize, Serialize};
use std::path::Path;

impl ReferenceBundle {
    pub fn payloads(&self) -> Option<[(ArtifactKind, &Path); 5]> {
        use ArtifactKind::*;
        Some([
            (ReferenceCdna, &self.cdna_path),
            (ReferenceGtf, &self.gtf_path),
            (ReferenceIndex, &self.kallisto_index_path),
            (ReferenceTx2Gene, &self.tx2gene_path),
            (
                ReferenceGeneAnnotation,
                self.gene_annotation_path.as_deref()?,
            ),
        ])
    }
}

/// Opaque compare-and-swap identity; deliberately distinct from scientific keys.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReferenceChoiceToken(String);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReferenceScope {
    Index,
    Analysis,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferencePolicy {
    organism: String,
    release: String,
    cdna: String,
    gtf: String,
    k: usize,
}
impl ReferencePolicy {
    pub fn from_config(config: &ProjectConfig) -> Self {
        Self {
            organism: config.refs.organism.clone(),
            release: config.refs.ensembl.clone(),
            cdna: config.refs.custom_cdna.clone(),
            gtf: config.refs.custom_gtf.clone(),
            k: config.refs.index_k,
        }
    }
    fn matches(&self, config: &ProjectConfig, scope: ReferenceScope) -> bool {
        let refs = &config.refs;
        self.organism == refs.organism
            && self.release == refs.ensembl
            && self.cdna == refs.custom_cdna
            && self.k == refs.index_k
            && (scope == ReferenceScope::Index || self.gtf == refs.custom_gtf)
    }
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceSelection {
    pub schema_version: u32,
    pub reference_id: String,
    pub generation: GenerationHead,
    pub policy: ReferencePolicy,
    pub cdna: ManifestArtifact,
    pub gtf: ManifestArtifact,
    pub index: ManifestArtifact,
    pub mapping: ManifestArtifact,
    pub annotation: ManifestArtifact,
}
impl ReferenceSelection {
    pub fn payloads(&self) -> [&ManifestArtifact; 5] {
        [
            &self.cdna,
            &self.gtf,
            &self.index,
            &self.mapping,
            &self.annotation,
        ]
    }

    pub fn matches_bundle(&self, bundle: &ReferenceBundle) -> bool {
        self.reference_id == bundle.id
            && bundle.payloads().is_some_and(|payloads| {
                payloads
                    .into_iter()
                    .zip(self.payloads())
                    .all(|((kind, path), file)| {
                        kind.as_str() == file.kind && path == Path::new(&file.path)
                    })
            })
    }

    /// Use the producer's or verified generation's output witnesses. Selection
    /// still checks each witness against the committed registration and seal.
    pub fn from_outputs(
        bundle: &ReferenceBundle,
        generation: GenerationHead,
        config: &ProjectConfig,
        outputs: &[ManifestArtifact],
    ) -> Result<Self> {
        let witness = |(kind, path): (ArtifactKind, &Path)| {
            outputs
                .iter()
                .find(|file| file.kind == kind.as_str() && Path::new(&file.path) == path)
                .cloned()
                .with_context(|| format!("missing reference output {}", path.display()))
        };
        let [cdna, gtf, index, mapping, annotation] = bundle
            .payloads()
            .context("reference annotation missing")?
            .map(witness);
        Ok(Self {
            schema_version: 1,
            reference_id: bundle.id.clone(),
            generation,
            policy: ReferencePolicy::from_config(config),
            cdna: cdna?,
            gtf: gtf?,
            index: index?,
            mapping: mapping?,
            annotation: annotation?,
        })
    }
    pub fn fingerprint(&self, scope: ReferenceScope) -> Result<String> {
        let files = match scope {
            ReferenceScope::Index => vec![&self.index],
            ReferenceScope::Analysis => vec![&self.index, &self.mapping, &self.annotation],
        };
        StageRequest::new(
            "reference_binding",
            1,
            match scope {
                ReferenceScope::Index => "index",
                ReferenceScope::Analysis => "analysis",
            },
        )
        .with_inputs(
            files
                .into_iter()
                .map(|file| InputIdentity {
                    role: file.kind.clone(),
                    name: file.kind.clone(),
                    sha256: file.checksum.clone(),
                    bytes: file.bytes,
                })
                .collect(),
        )
        .digest()
    }
    /// Choice identity includes provenance so an equivalent but older producer
    /// cannot replace a later explicit selection. Scientific cache keys use scopes.
    pub fn selection_token(&self) -> Result<ReferenceChoiceToken> {
        StageRequest::new("reference_choice", 1, self)
            .digest()
            .map(ReferenceChoiceToken)
    }
    pub fn verify_catalog(
        &self,
        db: &Database,
        config: &ProjectConfig,
        scope: ReferenceScope,
    ) -> Result<()> {
        let persisted: ProjectConfig = db.catalog_config()?;
        if !self.policy.matches(config, scope) || !self.policy.matches(&persisted, scope) {
            return Err(Condition::InputChanged.with_message(
                "reference settings changed during computation; retry with the current reference",
            ));
        }
        let selected = db.selected_reference()?.ok_or_else(|| {
            Condition::InputChanged
                .with_message("selected reference disappeared during computation")
        })?;
        if self.fingerprint(scope)? != selected.fingerprint(scope)? {
            return Err(Condition::InputChanged.with_message(
                "selected reference changed during computation; retry with the current reference",
            ));
        }
        Ok(())
    }
    pub fn verify_current(
        &self,
        db: &Database,
        config: &ProjectConfig,
        scope: ReferenceScope,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let checks = db.ownership_fence(Some(fence));
        checks.poll()?;
        self.verify_catalog(db, config, scope)?;
        db.verify_config_file(
            &Path::new(&db.project()?.root_dir).join("rnaa.toml"),
            &checks,
            "reference settings changed on disk during computation",
            |baseline, disk| {
                Ok(ReferencePolicy::from_config(baseline.unwrap_or(config)).matches(disk, scope))
            },
        )?;
        if !db.verify_generation_head_checked(&self.generation, &checks)? {
            return Err(Condition::InputChanged
                .with_message("reference generation failed integrity verification"));
        }
        for (path, file) in [
            (&config.refs.custom_cdna, &self.cdna),
            (&config.refs.custom_gtf, &self.gtf),
        ] {
            if !path.is_empty()
                && (scope == ReferenceScope::Analysis || file.kind == "REFERENCE_CDNA")
                && ManifestArtifact::snapshot_checked(&file.kind, Path::new(path), &checks)?
                    .checksum
                    != file.checksum
            {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "reference source changed during computation: {path}"
                )));
            }
        }
        Ok(())
    }
}
fn decode(
    connection: &Connection,
    db: &Database,
    current: bool,
) -> Result<Option<ReferenceSelection>> {
    let project = db.project_id();
    let row:Option<(String,String,String)>=connection.query_row("SELECT generation_id,fingerprint,descriptor_json FROM reference_selection WHERE project_id=?1",[project],|row|Ok((row.get(0)?,row.get(1)?,db.inspection_text(row,2)?))).optional()?;
    row.map(|(generation, fingerprint, json)| {
        let selection: ReferenceSelection = serde_json::from_str(&json)?;
        if selection.schema_version != 1
            || selection.generation.generation_id != generation
            || selection.fingerprint(ReferenceScope::Analysis)? != fingerprint
        {
            bail!("selected reference descriptor is corrupt");
        }
        validate_catalog(connection, db, &selection, current)?;
        Ok(selection)
    })
    .transpose()
}
fn validate_catalog(
    connection: &Connection,
    db: &Database,
    selection: &ReferenceSelection,
    current: bool,
) -> Result<()> {
    if selection.schema_version != 1
        || selection.generation.output_group != OutputGroup::Refs
        || selection.generation.subject != selection.reference_id
    {
        bail!("selected reference belongs to another output group or subject");
    }
    let mut query = connection.prepare_cached("SELECT g.inventory_json,g.artifacts_json FROM artifact_generations g
        WHERE g.project_id=?1 AND g.output_group='refs' AND g.subject=?2 AND g.generation_id=?3 AND g.state='COMMITTED'
        AND (?4=0 OR EXISTS(SELECT 1 FROM generation_heads h WHERE h.project_id=g.project_id AND h.output_group=g.output_group AND h.subject=g.subject AND h.generation_id=g.generation_id))")?;
    let mut rows = query.query(params![
        db.project_id(),
        selection.reference_id,
        selection.generation.generation_id,
        current
    ])?;
    let row = rows
        .next()?
        .context("selected reference has no matching committed head")?;
    let seal = db.validate_seal(
        &selection.generation.generation_id,
        OutputGroup::Refs,
        &selection.reference_id,
        db.inspection_optional_str(row, 0)?,
    )?;
    if seal.head != selection.generation {
        bail!("selected reference does not match its generation receipt");
    }
    let records =
        db.decode_registered_outputs(&seal, db.inspection_str(row, 1)?, &Fence::never())?;
    for (file, kind) in selection
        .payloads()
        .into_iter()
        .zip(OutputGroup::Refs.shared_payload_kinds())
    {
        if file.kind != kind.as_str()
            || !records
                .iter()
                .any(|record| record.kind == *kind && record.matches_witness(file))
        {
            bail!(
                "selected reference artifact does not match its committed registration: {}",
                file.path
            );
        }
    }
    Ok(())
}
impl Database {
    pub fn selected_reference(&self) -> Result<Option<ReferenceSelection>> {
        self.read(|connection| decode(connection, self, true))
    }
    /// Called in reference publication's transaction, or as an atomic cache selection.
    /// The expected choice token prevents a slower producer from replacing a newer choice.
    pub fn select_reference(
        &self,
        selection: &ReferenceSelection,
        expected: Option<&ReferenceChoiceToken>,
    ) -> Result<bool> {
        self.write(|connection| {
            let retired:bool=connection.query_row("SELECT EXISTS(SELECT 1 FROM generation_retirements WHERE generation_id=?1)",[&selection.generation.generation_id],|row|row.get(0))?;
            if retired {bail!("restore the retired reference before selecting it");}
            validate_catalog(connection, self, selection, true)?;
            let previous = decode(connection, self, false)?;
            let fingerprint = selection.fingerprint(ReferenceScope::Analysis)?;
            let old = previous.as_ref().map(|value| value.fingerprint(ReferenceScope::Analysis)).transpose()?;
            let semantic_change = old.as_deref() != Some(fingerprint.as_str());
            let previous_token=previous.as_ref().map(ReferenceSelection::selection_token).transpose()?;
            if previous_token.as_ref() != expected && previous.as_ref() != Some(selection) {
                bail!("reference selection changed while preparing a bundle; retry");
            }
            let config: String = connection.query_row(
                "SELECT config_json FROM projects WHERE project_id = ?1",
                [self.project_id()], |row| row.get(0),
            )?;
            let config: ProjectConfig = serde_json::from_str(&config)?;
            config.refs.validate()?;
            if selection.policy != ReferencePolicy::from_config(&config) {
                bail!("reference settings changed while preparing a bundle; retry");
            }
            if previous.as_ref() == Some(selection) { return Ok(false); }
            connection.execute(
                "INSERT INTO reference_selection(project_id,generation_id,fingerprint,descriptor_json,updated_at)
                 VALUES(?1,?2,?3,?4,?5) ON CONFLICT(project_id) DO UPDATE SET
                 generation_id=excluded.generation_id,fingerprint=excluded.fingerprint,
                 descriptor_json=excluded.descriptor_json,updated_at=excluded.updated_at",
                params![self.project_id(), selection.generation.generation_id, fingerprint,
                    serde_json::to_string(selection)?, now_rfc3339()],
            )?;
            if semantic_change {
                self.invalidate_analysis_tx(
                    connection, crate::AnalysisInvalidation::Existing, "selected reference changed",
                )?;
            }
            let context = serde_json::json!({
                "reference_id":selection.reference_id,
                "generation_id":selection.generation.generation_id,
                "fingerprint":fingerprint,
                "semantic_change":semantic_change,
            });
            connection.execute(
                "INSERT INTO events(project_id,ts,stage,message,context_json)
                 VALUES(?1,?2,'refs','reference selected',?3)",
                params![self.project_id(), now_rfc3339(), context.to_string()],
            )?;
            Ok(true)
        })
    }
}

#[cfg(test)]
mod tests;
