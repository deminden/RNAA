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
use rusqlite::params;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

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
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    include_alt: bool,
}
impl ReferencePolicy {
    pub fn from_config(config: &ProjectConfig) -> Self {
        Self {
            organism: config.refs.organism.clone(),
            release: config.refs.ensembl.clone(),
            cdna: config.refs.custom_cdna.clone(),
            gtf: config.refs.custom_gtf.clone(),
            k: config.refs.index_k,
            include_alt: config.refs.include_alt,
        }
    }
    fn matches(&self, config: &ProjectConfig, scope: ReferenceScope) -> bool {
        let refs = &config.refs;
        self.organism == refs.organism
            && self.release == refs.ensembl
            && self.cdna == refs.custom_cdna
            && self.k == refs.index_k
            && self.include_alt == refs.include_alt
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

    fn matches_bundle(&self, bundle: &ReferenceBundle) -> bool {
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
        let (scope, files): (_, &[_]) = match scope {
            ReferenceScope::Index => ("index", &[&self.index]),
            ReferenceScope::Analysis => {
                ("analysis", &[&self.index, &self.mapping, &self.annotation])
            }
        };
        let inputs = files
            .iter()
            .copied()
            .map(InputIdentity::from_role)
            .collect();
        StageRequest::new("reference_binding", 1, scope)
            .with_inputs(inputs)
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
        self.verify_selection(db, config, scope).map(drop)
    }
    fn verify_selection(
        &self,
        db: &Database,
        config: &ProjectConfig,
        scope: ReferenceScope,
    ) -> Result<PathBuf> {
        db.read_current_reference(|selected, fingerprint, row| {
            let (persisted, root) = reference_config(db, row)?;
            self.verify_policies(config, &persisted, scope)?;
            let selected_fingerprint = match scope {
                ReferenceScope::Analysis => fingerprint,
                ReferenceScope::Index => selected.fingerprint(scope)?,
            };
            if self.fingerprint(scope)? != selected_fingerprint {
                return Err(Condition::InputChanged.with_message(
                    "selected reference changed during computation; retry with the current reference",
                ));
            }
            Ok(root)
        })?
        .ok_or_else(|| {
            Condition::InputChanged
                .with_message("selected reference disappeared during computation")
        })
    }
    fn verify_policies(
        &self,
        config: &ProjectConfig,
        persisted: &ProjectConfig,
        scope: ReferenceScope,
    ) -> Result<()> {
        if self.policy.matches(config, scope) && self.policy.matches(persisted, scope) {
            Ok(())
        } else {
            Err(Condition::InputChanged.with_message(
                "reference settings changed during computation; retry with the current reference",
            ))
        }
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
        let root = self.verify_selection(db, config, scope)?;
        db.verify_config_file(
            &root.join("rnaa.toml"),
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
fn decode_selection(
    db: &Database,
    row: &rusqlite::Row<'_>,
) -> Result<(ReferenceSelection, String)> {
    let selection: ReferenceSelection = serde_json::from_str(db.inspection_str(row, 2)?)?;
    let fingerprint = selection.fingerprint(ReferenceScope::Analysis)?;
    if selection.schema_version != 1
        || selection.generation.generation_id != db.inspection_str(row, 0)?
        || fingerprint != db.inspection_str(row, 1)?
    {
        bail!("selected reference descriptor is corrupt");
    }
    Ok((selection, fingerprint))
}

fn stored_selection(
    connection: &Connection,
    db: &Database,
) -> Result<Option<(ReferenceSelection, String)>> {
    connection.query_optional_cached(
        "SELECT generation_id,fingerprint,descriptor_json FROM reference_selection WHERE project_id=?1",
        [db.project_id()],
        |row| decode_selection(db, row),
    )
}
fn reference_config(db: &Database, row: &rusqlite::Row<'_>) -> Result<(ProjectConfig, PathBuf)> {
    db.inspection_budget().charge_columns(row, 5..7)?;
    Ok((
        serde_json::from_str(db.inspection_str(row, 5)?)?,
        PathBuf::from(db.inspection_str(row, 6)?),
    ))
}

fn validate_catalog(
    connection: &Connection,
    db: &Database,
    selection: &ReferenceSelection,
    current: bool,
) -> Result<()> {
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
    validate_registration(
        db,
        selection,
        db.inspection_optional_str(row, 0)?,
        db.inspection_str(row, 1)?,
    )
}

fn validate_registration(
    db: &Database,
    selection: &ReferenceSelection,
    inventory: Option<&str>,
    records: &str,
) -> Result<()> {
    if selection.schema_version != 1
        || selection.generation.output_group != OutputGroup::Refs
        || selection.generation.subject != selection.reference_id
    {
        bail!("selected reference belongs to another output group or subject");
    }
    let seal = db.validate_seal(
        &selection.generation.generation_id,
        OutputGroup::Refs,
        &selection.reference_id,
        inventory,
    )?;
    if seal.head != selection.generation {
        bail!("selected reference does not match its generation receipt");
    }
    let records = db.decode_registered_outputs(&seal, records, &Fence::never())?;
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
    fn read_current_reference<T>(
        &self,
        read: impl FnOnce(ReferenceSelection, String, &rusqlite::Row<'_>) -> Result<T>,
    ) -> Result<Option<T>> {
        self.read_optional(
            "SELECT r.generation_id,r.fingerprint,r.descriptor_json,
                    g.inventory_json,g.artifacts_json,p.config_json,p.root_dir,g.subject
             FROM reference_selection r JOIN projects p USING(project_id)
             LEFT JOIN artifact_generations g
               ON g.generation_id=r.generation_id AND g.project_id=r.project_id
               AND g.output_group='refs' AND g.state='COMMITTED'
               AND EXISTS(SELECT 1 FROM generation_heads h
                   WHERE h.project_id=g.project_id AND h.output_group=g.output_group
                   AND h.subject=g.subject AND h.generation_id=g.generation_id)
             WHERE r.project_id=?1",
            [self.project_id()],
            |row| {
                let (selected, fingerprint) = decode_selection(self, row)?;
                if self.inspection_optional_str(row, 7)? != Some(selected.reference_id.as_str()) {
                    bail!("selected reference has no matching committed head");
                }
                validate_registration(
                    self,
                    &selected,
                    self.inspection_optional_str(row, 3)?,
                    self.inspection_str(row, 4)?,
                )?;
                read(selected, fingerprint, row)
            },
        )
    }

    /// Validate the selected payload and saved settings in one read snapshot.
    pub fn pin_reference(
        &self,
        bundle: &ReferenceBundle,
        config: &ProjectConfig,
        scope: ReferenceScope,
    ) -> Result<ReferenceSelection> {
        self.read_current_reference(|selected, _, row| {
            if !selected.matches_bundle(bundle) {
                return Err(Condition::InputChanged.with_message(
                    "selected reference changed while preparing the workflow; retry",
                ));
            }
            let (persisted, _) = reference_config(self, row)?;
            selected.verify_policies(config, &persisted, scope)?;
            Ok(selected)
        })?
        .context("no verified reference is selected; prepare references first")
    }

    pub fn selected_reference(&self) -> Result<Option<ReferenceSelection>> {
        self.read_current_reference(|selection, _, _| Ok(selection))
    }
    /// Called in reference publication's transaction, or as an atomic cache selection.
    /// The expected choice token prevents a slower producer from replacing a newer choice.
    pub fn select_reference(
        &self,
        selection: &ReferenceSelection,
        expected: Option<&ReferenceChoiceToken>,
    ) -> Result<bool> {
        self.write(|connection| {
            if Self::generation_retired_in(connection, &selection.generation.generation_id)? {
                bail!("restore the retired reference before selecting it");
            }
            validate_catalog(connection, self, selection, true)?;
            let previous = stored_selection(connection, self)?;
            let unchanged = previous.as_ref().is_some_and(|(old, _)| old == selection);
            if !unchanged {
                let token = previous.as_ref().map(|(old, _)| {
                    validate_catalog(connection, self, old, false)?;
                    old.selection_token()
                }).transpose()?;
                if token.as_ref() != expected {
                    bail!("reference selection changed while preparing a bundle; retry");
                }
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
            if unchanged { return Ok(false); }
            let fingerprint = selection.fingerprint(ReferenceScope::Analysis)?;
            let semantic_change = previous.as_ref().is_none_or(|(_, old)| *old != fingerprint);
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
