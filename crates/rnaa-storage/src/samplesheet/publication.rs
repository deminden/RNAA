//! Immutable metadata witnesses and a transactional head with replayable view installation.
use super::{ColumnMap, RunSheet, render_samplesheet};
use crate::error::{Condition, tag};
use crate::util::{now_rfc3339, publish_file, write_json_pretty};
use crate::{ArtifactRecord, Database, Fence, ManifestArtifact, ProjectPaths, RunRecord};
use anyhow::{Context, Result};
use rnaa_runtime::CopyingReader;
use rusqlite::params;
use serde::{Deserialize, Serialize};
use std::{
    fs,
    io::{self, Write},
    path::Path,
};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum ConflictPolicy {
    #[default]
    Fail,
    KeepLocal,
    UseSource,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Publication {
    pub schema_version: u32,
    pub publication_id: String,
    pub project_id: String,
    pub parent: Option<String>,
    pub policy: ConflictPolicy,
    pub generated: ManifestArtifact,
    pub history_generated: ManifestArtifact,
    pub history_merged: ManifestArtifact,
    pub local: Option<ManifestArtifact>,
    pub merged: ManifestArtifact,
    pub column_map: ManifestArtifact,
    pub sources: Vec<ManifestArtifact>,
    pub source_observations: Vec<ManifestArtifact>,
}
impl Publication {
    pub fn verify(&self) -> Result<()> {
        self.verify_remaining(&[], &Fence::never())
    }

    fn verify_remaining(&self, consumed: &[&ManifestArtifact], fence: &Fence<'_>) -> Result<()> {
        if self.schema_version != 1 || uuid::Uuid::parse_str(&self.publication_id).is_err() {
            return Err(
                Condition::InputChanged.with_message("invalid metadata publication identity")
            );
        }
        for input in [
            &self.generated,
            &self.merged,
            &self.column_map,
            &self.history_generated,
            &self.history_merged,
        ]
        .into_iter()
        .chain(self.local.iter())
        .chain(&self.sources)
        .filter(|input| !consumed.contains(input))
        {
            input.require_current(
                fence,
                format_args!(
                    "metadata publication witness is missing or corrupt: {}",
                    input.path
                ),
            )?;
        }
        let receipt = Path::new(&self.generated.path)
            .parent()
            .context("metadata witness has no directory")?
            .join("receipt.json");
        let receipt = fs::read(receipt).map_err(|error| {
            if error.kind() == std::io::ErrorKind::NotFound {
                Condition::InputChanged.with_message("metadata publication receipt is missing")
            } else {
                error.into()
            }
        })?;
        let recorded: Self = serde_json::from_slice(&receipt)
            .context("metadata publication receipt is invalid")
            .map_err(|error| tag(error, Condition::InputChanged))?;
        if recorded != *self {
            return Err(Condition::InputChanged
                .with_message("metadata receipt differs from its committed catalog descriptor"));
        }
        if self.sources.len() != self.source_observations.len() + 1
            || self
                .sources
                .iter()
                .skip(1)
                .zip(&self.source_observations)
                .any(|(copy, original)| !copy.same_content(original) || copy.kind != original.kind)
        {
            return Err(Condition::InputChanged
                .with_message("metadata source witness inventory is inconsistent"));
        }
        Ok(())
    }
}

/// Prepared on disk before publication; failed/superseded candidates remain inspectable.
pub struct PreparedPublication {
    publication: Publication,
    observed_local: Option<ManifestArtifact>,
    observed_map: ManifestArtifact,
}

impl PreparedPublication {
    pub fn prepare(
        db: &Database,
        paths: &ProjectPaths,
        runs: &[RunRecord],
        artifacts: &[ArtifactRecord],
        map: &ColumnMap,
        policy: ConflictPolicy,
        source_observations: &[ManifestArtifact],
    ) -> Result<Self> {
        let fence = &db.job_fence();
        recover_view(db, paths, policy, fence)?;
        let previous = db.metadata_publication()?;
        let observed_local = paths
            .samplesheet_path()
            .exists()
            .then(|| ManifestArtifact::snapshot("EDITABLE_METADATA", &paths.samplesheet_path()))
            .transpose()?;
        let observed_map = ManifestArtifact::snapshot("COLUMN_MAP", &paths.column_map_path())?;
        let id = uuid::Uuid::new_v4().to_string();
        let dir = paths.metadata_dir.join("revisions").join(&id);
        fs::create_dir_all(&dir)?;
        let generated_bytes = render_samplesheet(db.project_id(), runs, artifacts, map)?;
        let generated =
            snapshot_output("GENERATED_METADATA", &dir.join("generated.tsv"), |output| {
                Ok(output.write_all(&generated_bytes)?)
            })?;
        let sources = snapshot_resolver_sources(&dir, runs, source_observations)?;
        let local_path = dir.join("local.tsv");
        let editable = observed_local
            .as_ref()
            .map(|source| {
                source.publish_copy(&local_path, fence, |input, output| {
                    let mut copy = CopyingReader { input, output };
                    let sheet = RunSheet::parse(&mut copy, fence);
                    // Retain the complete edit for diagnosis even if parsing fails.
                    io::copy(&mut copy, &mut io::sink())?;
                    Ok(sheet)
                })
            })
            .transpose()?;
        let local = observed_local
            .as_ref()
            .map(|source| source.at_path(&local_path).with_kind("EDITED_METADATA"));
        let column_map = observed_map.copy_to(&dir.join("column_map.tsv"), fence)?;
        let (history_generated, history_merged, merged) = snapshot_merged_views(
            &dir,
            &generated_bytes,
            previous.as_ref(),
            editable.transpose()?.as_ref(),
            policy,
            fence,
        )?;
        let publication = Publication {
            schema_version: 1,
            publication_id: id,
            project_id: db.project_id().into(),
            parent: previous.map(|p| p.publication_id),
            policy,
            generated,
            history_generated,
            history_merged,
            local,
            merged,
            column_map,
            sources,
            source_observations: source_observations.to_vec(),
        };
        write_json_pretty(&dir.join("receipt.json"), &publication)?;
        let prepared = Self {
            publication,
            observed_local,
            observed_map,
        };
        prepared.verify_sources(paths)?;
        prepared.publication.verify_remaining(&[], fence)?;
        Ok(prepared)
    }

    pub fn publication(&self) -> &Publication {
        &self.publication
    }

    pub fn verify_sources(&self, paths: &ProjectPaths) -> Result<()> {
        if !matches_observation(&self.observed_local, &paths.samplesheet_path())?
            || !self.observed_map.matches_file()?
        {
            return Err(Condition::InputChanged.with_message(
                "editable metadata or column map changed during refresh; retry without overwriting the edit",
            ));
        }
        for source in &self.publication.source_observations {
            source.require_current(
                &Fence::never(),
                format_args!("metadata source changed during refresh: {}", source.path),
            )?;
        }
        Ok(())
    }

    /// Call after verifying witnesses/sources outside the writer transaction.
    /// Immutable payloads are already prepared; only the catalog head is checked here.
    pub fn commit_catalog_preverified(&self, db: &Database) -> Result<()> {
        db.atomic_or_current(|db| self.commit_in_transaction(db))
    }
    fn commit_in_transaction(&self, db: &Database) -> Result<()> {
        if self.publication.project_id != db.project_id() {
            return Err(Condition::InvalidInput
                .with_message("metadata publication belongs to another project"));
        }
        if db.metadata_publication()?.map(|p| p.publication_id) != self.publication.parent {
            return Err(
                Condition::InputChanged.with_message("metadata refresh was superseded; retry")
            );
        }
        db.write(|conn| {
                conn.execute("INSERT INTO metadata_publications(publication_id, project_id, descriptor_json, created_at) VALUES (?1, ?2, ?3, ?4)",
                    params![self.publication.publication_id, db.project_id(), serde_json::to_string(&self.publication)?, now_rfc3339()])?;
                conn.execute("INSERT INTO metadata_heads(project_id, publication_id) VALUES (?1, ?2) ON CONFLICT(project_id) DO UPDATE SET publication_id = excluded.publication_id",
                    params![db.project_id(), self.publication.publication_id])?;
                Ok(())
            })?;
        db.append_event("metadata", None, "published metadata revision", serde_json::json!({"publication_id":self.publication.publication_id,"parent":self.publication.parent,"policy":self.publication.policy}))?;
        Ok(())
    }
}

fn snapshot_resolver_sources(
    dir: &Path,
    runs: &[RunRecord],
    source_observations: &[ManifestArtifact],
) -> Result<Vec<ManifestArtifact>> {
    let mut sources = vec![snapshot_output(
        "RESOLVED_RUNS",
        &dir.join("runs.json"),
        |output| {
            let mut output = io::BufWriter::new(output);
            serde_json::to_writer_pretty(&mut output, runs)?;
            Ok(output.flush()?)
        },
    )?];
    for (i, source) in source_observations.iter().enumerate() {
        sources.push(source.copy_to(&dir.join(format!("source-{i}.tsv")), &Fence::never())?);
    }
    Ok(sources)
}

fn snapshot_merged_views(
    dir: &Path,
    generated_bytes: &[u8],
    previous: Option<&Publication>,
    editable: Option<&RunSheet>,
    policy: ConflictPolicy,
    fence: &Fence<'_>,
) -> Result<(ManifestArtifact, ManifestArtifact, ManifestArtifact)> {
    let remote = RunSheet::parse(generated_bytes, fence)?;
    let read = |source| RunSheet::read(source, fence);
    let editable = editable.unwrap_or(&remote);
    let history = previous
        .map(|old| {
            old.verify_remaining(&[&old.history_generated, &old.history_merged], fence)?;
            Ok::<_, anyhow::Error>((
                read(&old.history_generated)?,
                read(&old.history_merged)?.overlay(editable),
            ))
        })
        .transpose()?;
    let (baseline, local_table) = history
        .as_ref()
        .map_or((&remote, editable), |(base, local)| (base, local));
    let all_source = baseline.overlay(&remote);
    let merged_path = dir.join("merged.tsv");
    let history_path = dir.join("history_merged.tsv");
    publish_file(
        &merged_path,
        |merged| {
            publish_file(
                &history_path,
                |history| {
                    RunSheet::merge(
                        baseline,
                        local_table,
                        &all_source,
                        policy,
                        history.as_file_mut(),
                        Some((&remote, merged.as_file_mut())),
                    )
                },
                fence,
            )
        },
        fence,
    )
    .with_context(|| format!("refresh candidate versions retained at {}", dir.display()))?;
    let history_generated = snapshot_output(
        "GENERATED_METADATA_HISTORY",
        &dir.join("history_generated.tsv"),
        |output| all_source.render(output),
    )?;
    let history_merged = ManifestArtifact::snapshot("MERGED_METADATA_HISTORY", &history_path)?;
    let merged = ManifestArtifact::snapshot("PUBLISHED_METADATA", &merged_path)?;
    Ok((history_generated, history_merged, merged))
}

impl Database {
    pub fn metadata_publication(&self) -> Result<Option<Publication>> {
        Ok(self.metadata_head()?.map(|(publication, _)| publication))
    }

    fn metadata_head(&self) -> Result<Option<(Publication, Option<String>)>> {
        self.read_optional(
            "SELECT p.publication_id, p.descriptor_json, h.installed_id
             FROM metadata_heads h JOIN metadata_publications p ON p.publication_id = h.publication_id
             WHERE h.project_id = ?1",
            [self.project_id()],
            |row| {
                let publication: Publication = serde_json::from_str(self.inspection_str(row, 1)?)
                    .context("metadata publication descriptor is invalid")
                    .map_err(|error| tag(error, Condition::InputChanged))?;
                if publication.project_id != self.project_id() || publication.publication_id != self.inspection_str(row, 0)? {
                    return Err(Condition::InputChanged.with_message("metadata publication belongs to another project or identity"));
                }
                Ok((publication, row.get(2)?))
            },
        )
    }
}

/// Replay a committed but uninstalled view. A later editor's changes are merged
/// against the exact pre-publication view, never mistaken for source-side edits.
pub fn recover_view(
    db: &Database,
    paths: &ProjectPaths,
    policy: ConflictPolicy,
    fence: &Fence<'_>,
) -> Result<()> {
    let Some((head, installed)) = db.metadata_head()? else {
        return Ok(());
    };
    if installed.as_deref() == Some(&head.publication_id) && paths.samplesheet_path().exists() {
        return Ok(());
    }
    fence.poll()?;
    head.verify_remaining(&[&head.merged], fence)?;
    let path = paths.samplesheet_path();
    let current = path
        .exists()
        .then(|| ManifestArtifact::snapshot_checked("EDITABLE_METADATA", &path, fence))
        .transpose()?;
    publish_file(
        &path,
        |staged| {
            let output = staged.as_file_mut();
            if let Some(edited) = &current
                && !edited.same_content(&head.merged)
                && !head
                    .local
                    .as_ref()
                    .is_some_and(|local| edited.same_content(local))
            {
                let read = |source| RunSheet::read(source, fence);
                let remote = read(&head.merged)?;
                let base = head.local.as_ref().map(read).transpose()?;
                RunSheet::merge(base.as_ref().unwrap_or(&remote), &read(edited)?, &remote, policy, output, None)
                    .context("pending metadata publication conflicts with a later edit; retained receipt records both original versions")?;
            } else {
                head.merged.copy_into(output, fence)?;
            }
            if !matches_observation(&current, &path)? {
                return Err(Condition::InputChanged
                    .with_message("metadata changed while recovering its view; retry"));
            }
            Ok(())
        },
        fence,
    )?;
    db.write(|conn| {
        let changed = conn.execute("UPDATE metadata_heads SET installed_id = ?1 WHERE project_id = ?2 AND publication_id = ?1", params![head.publication_id, db.project_id()])?;
        if changed != 1 {
            return Err(Condition::InputChanged.with_message("metadata publication was superseded during view recovery"));
        }
        Ok(())
    })
}

fn matches_observation(observed: &Option<ManifestArtifact>, path: &Path) -> Result<bool> {
    match observed {
        Some(previous) if path.exists() => previous.at_path(path).matches_file(),
        None => Ok(!path.exists()),
        _ => Ok(false),
    }
}
fn snapshot_output(
    kind: &str,
    path: &Path,
    emit: impl FnOnce(&mut fs::File) -> Result<()>,
) -> Result<ManifestArtifact> {
    publish_file(path, |staged| emit(staged.as_file_mut()), &Fence::never())?;
    ManifestArtifact::snapshot(kind, path)
}

#[cfg(test)]
mod tests;
