//! Artifact, shared-blob and retained-input catalog access.
use super::{Connection, Database};
use crate::fingerprint::RetainedInput;
use crate::generations::retained_views::{catalog, metadata_limit};
use crate::model::{ArtifactKind, ArtifactRecord};
use crate::util::now_rfc3339;
use anyhow::{Context, Result};
use rusqlite::{Params, Row, params, params_from_iter};
use std::collections::BTreeSet;

impl Database {
    pub fn record_artifact(&self, artifact: &ArtifactRecord) -> Result<()> {
        self.record_artifacts([artifact])
    }

    /// Register an entire publication or restore group under one catalog write.
    pub fn record_artifacts<'a>(
        &self,
        artifacts: impl IntoIterator<Item = &'a ArtifactRecord>,
    ) -> Result<()> {
        let mut artifacts = artifacts.into_iter().peekable();
        if artifacts.peek().is_none() {
            return Ok(());
        }
        self.write(|conn| {
            let mut insert = conn.prepare_cached(
                "INSERT OR REPLACE INTO artifacts
                    (project_id, run_accession, kind, path, blob_id, shared_path, checksum_type, checksum, bytes, created_at)
                 SELECT ?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10
                 WHERE NOT EXISTS (SELECT 1 FROM generation_files f
                    JOIN generation_retirements r ON r.generation_id=f.generation_id WHERE f.path=?11)",
            )?;
            for artifact in artifacts {
                let canonical = crate::generations::canonical_missing_path(std::path::Path::new(&artifact.path))?;
                let changed = insert.execute(params![
                    artifact.project_id,
                    artifact.run_accession,
                    artifact.kind.as_str(),
                    artifact.path,
                    artifact.blob_id,
                    artifact.shared_path,
                    artifact.checksum_type,
                    artifact.checksum,
                    artifact.bytes as i64,
                    artifact.created_at,
                    canonical.to_string_lossy().as_ref(),
                ])
                .with_context(|| format!("failed to record artifact {}", artifact.path))?;
                if changed != 1 {
                    anyhow::bail!("restore a retired generation before registering its artifacts");
                }
            }
            Ok(())
        })
    }

    /// Reserve a reader for the largest registered output of this type before
    /// decoding the selected generation's inventory.
    pub fn largest_native_artifact_bytes(&self, kind: ArtifactKind) -> Result<u64> {
        let bytes: i64 = self.read_row(
            "SELECT COALESCE(MAX(bytes), 0) FROM artifacts
             WHERE project_id = ?1 AND kind = ?2 AND substr(path, -3) = '.h5'",
            params![self.project_id(), kind.as_str()],
            |row| row.get(0),
        )?;
        u64::try_from(bytes).context("registered native artifact has a negative size")
    }

    pub fn list_artifacts(&self) -> Result<Vec<ArtifactRecord>> {
        self.list_artifacts_for_run(None)
    }

    /// Find runs with any registered role in one snapshot. Callers recheck
    /// candidate evidence after acquiring the relevant writer lock.
    pub fn runs_with_artifacts<'a>(
        &self,
        accessions: impl Iterator<Item = &'a str>,
        kinds: &[ArtifactKind],
    ) -> Result<BTreeSet<String>> {
        let accessions = accessions.collect::<Vec<_>>();
        if accessions.is_empty() || kinds.is_empty() {
            return Ok(BTreeSet::new());
        }
        let requested = serde_json::to_string(&accessions)?;
        let kinds =
            serde_json::to_string(&kinds.iter().map(|kind| kind.as_str()).collect::<Vec<_>>())?;
        self.read_cached_rows(
            "SELECT requested.value FROM json_each(?2) AS requested
             WHERE EXISTS (SELECT 1 FROM artifacts a WHERE a.project_id=?1
               AND a.run_accession=requested.value AND a.kind IN (SELECT value FROM json_each(?3)))",
            params![self.project_id(), requested, kinds],
            |row| Ok(row.get(0)?),
        )
    }

    pub fn list_artifacts_for_run(
        &self,
        run_accession: Option<&str>,
    ) -> Result<Vec<ArtifactRecord>> {
        let filter = run_accession.map_or("", |_| "WHERE a.run_accession=?1");
        self.query_artifacts("", filter, params_from_iter(run_accession))
    }

    pub(crate) fn registered_run_artifact(
        &self,
        run: &str,
        path: &str,
    ) -> Result<Option<ArtifactRecord>> {
        Ok(self
            .query_artifacts(
                "",
                "WHERE a.project_id=?1 AND a.path=?2 AND a.run_accession=?3",
                params![self.project_id(), path, run],
            )?
            .pop())
    }

    /// Read the requested artifact roles for selected runs, including shared view overlays.
    pub fn run_artifacts_by_kind<'a, 'b>(
        &self,
        runs: impl IntoIterator<Item = &'a str>,
        kinds: impl IntoIterator<Item = &'b ArtifactKind>,
    ) -> Result<Vec<ArtifactRecord>> {
        let runs = runs.into_iter().collect::<Vec<_>>();
        let kinds = kinds
            .into_iter()
            .map(|kind| kind.as_str())
            .collect::<Vec<_>>();
        if runs.is_empty() || kinds.is_empty() {
            return Ok(Vec::new());
        }
        self.query_artifacts(
            // Keep work proportional to the selected runs. SQLite otherwise
            // prefers the project ID index and walks the project's full history.
            "INDEXED BY idx_artifacts_run",
            "WHERE a.project_id=?1 AND a.run_accession IN (SELECT value FROM json_each(?2))
               AND a.kind IN (SELECT value FROM json_each(?3))",
            params![
                self.project_id(),
                serde_json::to_string(&runs)?,
                serde_json::to_string(&kinds)?,
            ],
        )
    }

    fn query_artifacts(
        &self,
        index: &str,
        filter: &str,
        params: impl Params,
    ) -> Result<Vec<ArtifactRecord>> {
        self.read(|conn| {
            let mut stmt = conn.prepare_cached(&format!(
                "SELECT a.project_id, a.run_accession, a.kind, a.path, a.blob_id, a.shared_path,
                        a.checksum_type, a.checksum, a.bytes, a.created_at,
                        v.generation_id, v.descriptor_json, v.descriptor_sha256, v.state,
                        v.method, v.view_identity_json, EXISTS (
                            SELECT 1 FROM generation_shared_views other
                            WHERE other.project_id=v.project_id AND other.artifact_path=v.artifact_path
                              AND other.generation_id<>v.generation_id
                        )
                 FROM artifacts a {index}
                 LEFT JOIN generation_shared_views v ON v.project_id=a.project_id AND v.artifact_path=a.path
                 {filter}"
            ))?;
            let mut rows = stmt.query(params)?;
            let mut budget = self.inspection_budget();
            let maximum = metadata_limit(self)?;
            let mut artifacts = Vec::new();
            while let Some(row) = rows.next()? {
                const VIEW_START: usize = 10;
                budget.charge_columns(row, 0..VIEW_START)?;
                let mut artifact = parse_artifact(row)?;
                catalog::overlay_record(conn, self.path(), row, VIEW_START, &mut artifact, maximum)?;
                artifacts.push(artifact);
            }
            // Sort the decoded registrations so SQLite never has to sort or buffer
            // the unbounded view documents before their borrowed-cell checks.
            artifacts.sort_unstable_by(|a, b| {
                (a.kind.as_str(), &a.path, &a.project_id)
                    .cmp(&(b.kind.as_str(), &b.path, &b.project_id))
            });
            Ok(artifacts)
        })
    }

    pub fn delete_artifact(&self, path: &str) -> Result<()> {
        self.write(|conn| {
            conn.execute("DELETE FROM artifacts WHERE path = ?1", params![path])
                .with_context(|| format!("failed to delete artifact record {path}"))?;
            Ok(())
        })
    }

    /// Record an authorized removal in the same transaction as the other receipts.
    pub(crate) fn insert_retained_input(
        &self,
        conn: &Connection,
        run: &str,
        generation: &str,
        artifact: &crate::manifest::ManifestArtifact,
    ) -> Result<()> {
        conn.execute_cached("INSERT OR REPLACE INTO retained_inputs (project_id, run_accession, generation_sha256, path, artifact_json, recorded_at) VALUES (?1, ?2, ?3, ?4, ?5, ?6)",
            params![self.project_id, run, generation, artifact.path, serde_json::to_string(artifact)?, now_rfc3339()])?;
        Ok(())
    }

    pub(crate) fn permanent_retained_inputs(&self, run: &str) -> Result<Vec<RetainedInput>> {
        self.read_cached_rows(
            "SELECT generation_sha256, artifact_json FROM retained_inputs WHERE project_id = ?1 AND run_accession = ?2",
            params![self.project_id, run],
            |row| {
                Ok(RetainedInput {
                    generation_sha256: row.get(0)?,
                    artifact: serde_json::from_str(row.get_ref(1)?.as_str()?)?,
                })
            },
        )
    }

    pub fn retained_inputs(&self, run: &str) -> Result<Vec<RetainedInput>> {
        self.retained_input_evidence(run, None)
    }

    pub fn disk_usage_bytes(&self) -> Result<u64> {
        self.read(|conn| {
            let total: Option<i64> =
                conn.query_row("SELECT SUM(bytes) FROM artifacts", [], |row| row.get(0))?;
            Ok(total.unwrap_or_default() as u64)
        })
    }
}

fn parse_artifact(row: &Row<'_>) -> rusqlite::Result<ArtifactRecord> {
    let kind_text: String = row.get(2)?;
    let bytes: i64 = row.get(8)?;
    let kind = super::parse_catalog_enum(2, &kind_text)?;
    Ok(ArtifactRecord {
        project_id: row.get(0)?,
        run_accession: row.get(1)?,
        kind,
        path: row.get(3)?,
        blob_id: row.get(4)?,
        shared_path: row.get(5)?,
        checksum_type: row.get(6)?,
        checksum: row.get(7)?,
        bytes: bytes as u64,
        created_at: row.get(9)?,
    })
}
