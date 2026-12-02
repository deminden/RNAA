//! Publication planning uses scalar catalog lengths and a bounded file inventory.
use super::*;
use crate::cohorts::CohortSnapshot;
use crate::resources::ResourceReservation;
use inspection::CohortMetadataScope;

const PUBLICATION_COLUMNS: [(&str, &str); 7] = [
    (
        "artifacts",
        "project_id,run_accession,kind,path,checksum_type,checksum,bytes,created_at,blob_id,shared_path",
    ),
    (
        "reference_selection",
        "project_id,generation_id,fingerprint,descriptor_json,updated_at",
    ),
    ("eligibility_heads", "project_id,run_accession,decision_id"),
    (
        "retained_inputs",
        "project_id,run_accession,generation_sha256,path,artifact_json,recorded_at",
    ),
    (
        "generation_pruned_files",
        "project_id,run_accession,producer_generation_id,consumer_generation_id,quant_manifest_sha256,path,artifact_json,recorded_at",
    ),
    (
        "generation_binding_pruning",
        "producer_generation_id,path,binding_id,binding_sha256,quant_manifest_sha256,artifact_json",
    ),
    (
        "file_trash",
        "trash_id,project_id,run_accession,canonical_source,operation_id,state,descriptor_json,descriptor_sha256,created_at_ms,purge_after_ms",
    ),
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PublicationPayloadPlan {
    pub encoded_bytes: u64,
    pub files: u64,
    fingerprint: String,
}

impl PublicationPayloadPlan {
    /// Decoded inventory, an optional producer manifest, and catalog workspace.
    pub fn catalog_metadata_bytes(&self, manifest_bytes: u64) -> Result<u64> {
        self.encoded_bytes
            .checked_mul(4)
            .and_then(|bytes| bytes.checked_add(manifest_bytes))
            .and_then(|bytes| bytes.checked_add(64 * 1024))
            .context("publication payload metadata estimate overflow")
    }
}

pub enum PayloadWitnesses<I> {
    /// Use witnesses to estimate required space. The seal will verify them.
    Estimate(I),
    /// Authenticate every supplied witness during the inventory scan.
    Verify(I),
}

impl Generation {
    /// Plan the inventory allowance and check supplied producer witnesses as requested.
    pub fn publication_payload_plan<'a>(
        &self,
        witnesses: PayloadWitnesses<impl IntoIterator<Item = &'a ManifestArtifact>>,
        fence: &Fence<'_>,
    ) -> Result<PublicationPayloadPlan> {
        let limits = GenerationInspectionLimits {
            max_json_bytes: 16 * 1024 * 1024,
            max_tree_entries: 4096,
            max_catalog_rows: 4096,
            max_tree_depth: 64,
            config_file_bytes: None,
        };
        let checks = self.db.ownership_fence(Some(fence));
        let (mode, expected) = match witnesses {
            PayloadWitnesses::Estimate(files) => (inventory::InventoryMode::Plan, files),
            PayloadWitnesses::Verify(files) => (inventory::InventoryMode::Inspect, files),
        };
        let files = inventory::collect_payload(
            &self.head.payload_path,
            mode,
            Some(limits),
            expected,
            &checks,
        )?;
        let encoded = crate::util::json_compact_encoding_checked(
            &files,
            Some(limits.max_json_bytes),
            &checks,
        )?;
        Ok(PublicationPayloadPlan {
            encoded_bytes: encoded.bytes,
            files: files.len() as u64,
            fingerprint: encoded.sha256,
        })
    }

    /// Keep the allowance through decoded metadata lifetimes, rollback and the
    /// atomic commit. A shared Arc lets current-source validation retain the same
    /// allowance without a nested CPU wait or premature release. The returned
    /// scoped handle keeps the same owned-job fence.
    pub fn admit_publication(
        &mut self,
        reservation: impl Into<std::sync::Arc<ResourceReservation>>,
        limits: GenerationInspectionLimits,
    ) -> Result<Database> {
        let reservation = reservation.into();
        self.db.check_job()?;
        if self.seal.is_some() || self.committed || self.publication_reservation.is_some() {
            bail!("publication admission requires an unsealed generation");
        }
        let project = self.db.canonical_project_root()?;
        if !self
            .head
            .owns_reservation(&reservation.snapshot().owner, &project)
        {
            bail!(
                "publication reservation does not belong to the generation's project and attempt"
            );
        }
        self.db = self.db.with_inspection_limits(limits)?;
        self.publication_reservation = Some(reservation);
        Ok(self.db.clone())
    }
}

impl Database {
    /// QC may inspect retained count history, bindings and pruning receipts as
    /// well as current heads. Count collections in full, but only the largest
    /// generation document: historical inventories are decoded one at a time.
    pub fn publication_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.plan_publication_metadata(
            CohortMetadataScope::All,
            GenerationMetadataPlan::CATALOG_MEMORY_FACTOR,
        )
    }

    /// Analysis publication rereads run metadata from the frozen active cohort.
    /// Producer histories remain project-wide, including dependencies of member runs.
    pub fn analysis_publication_metadata_plan(
        &self,
        cohort: &CohortSnapshot,
    ) -> Result<GenerationMetadataPlan> {
        let runs_json = cohort
            .explicit_run_accessions()
            .map(|runs| serde_json::to_string(&runs.collect::<Vec<_>>()))
            .transpose()?;
        self.plan_publication_metadata(
            runs_json
                .as_deref()
                .map_or(CohortMetadataScope::All, CohortMetadataScope::Selected),
            GenerationMetadataPlan::ANALYSIS_CATALOG_MEMORY_FACTOR,
        )
    }

    pub fn custom_matrix_metadata_plan(
        &self,
        cohort: &CohortSnapshot,
    ) -> Result<GenerationMetadataPlan> {
        self.analysis_publication_metadata_plan(cohort)?
            .with_additional_metadata(self.run_sample_identity_bytes()?)
    }

    /// Per-run publication loads the target run's metadata and registrations.
    /// Dependency checks can still decode producer documents from other runs.
    pub fn run_publication_metadata_plan(&self, run: &str) -> Result<GenerationMetadataPlan> {
        self.plan_publication_metadata(
            CohortMetadataScope::Run(run),
            GenerationMetadataPlan::CATALOG_MEMORY_FACTOR,
        )
    }

    /// Fresh downloads have no local producer dependencies. Their commit
    /// rereads the run and project settings and replaces its input registrations.
    pub fn download_publication_metadata_plan(&self, run: &str) -> Result<GenerationMetadataPlan> {
        // Direct FASTQ publication can retire the selected extract and
        // download registrations together. A first download can instead
        // replace raw inputs registered directly for this run.
        let mut plan = self.ingest_metadata_plan(
            run,
            "SELECT COALESCE((SELECT SUM(128 + octet_length(g.artifacts_json))
                   FROM generation_heads h JOIN artifact_generations g ON h.generation_id=g.generation_id
                   WHERE h.project_id=?1 AND h.subject=?2 AND h.output_group IN ('download','extract')
                     AND g.state='COMMITTED'),0) +
                 COALESCE((SELECT SUM(64 + octet_length(path)) FROM artifacts INDEXED BY idx_artifacts_run
                   WHERE project_id=?1 AND run_accession=?2
                     AND kind IN ('FASTQ_R1','FASTQ_R2','FASTQ_SINGLE','SRA')),0)",
            params![self.project_id(), run],
            "download catalog allowance overflow",
        )?;
        plan.memory_bytes -= GenerationMetadataPlan::PROCESS_MEMORY_BYTES
            - GenerationMetadataPlan::DOWNLOAD_PROCESS_MEMORY_BYTES;
        Ok(plan)
    }

    fn plan_publication_metadata(
        &self,
        scope: CohortMetadataScope<'_>,
        memory_factor: u64,
    ) -> Result<GenerationMetadataPlan> {
        // Unlike export inspection, publication must also inspect historical
        // counts not reachable from either current analysis head. Scalar maxima
        // below cover them without materializing a recursive reachability set.
        let run = match scope {
            CohortMetadataScope::Run(run) => Some(run),
            _ => None,
        };
        self.check_job()?;
        let (cohort, encoded) = self.read(|connection| {
            let cohort = self.cohort_metadata_bytes(connection, scope)?;
            if let Some(job) = &self.job { job.check(connection)?; }
            let tables = PUBLICATION_COLUMNS.map(|(table, columns)| {
                let filter = if run.is_some() && matches!(table, "artifacts" | "eligibility_heads" | "retained_inputs") {
                    " WHERE run_accession=?1 OR run_accession IS NULL"
                } else {
                    ""
                };
                (table, columns, 128, filter)
            });
            let mut total = connection.catalog_rows_bytes(&tables, rusqlite::params_from_iter(run))?;
            if let Some(job) = &self.job { job.check(connection)?; }
            let records = connection.catalog_rows_bytes(
                &[
                    (
                        "eligibility_heads h JOIN eligibility_decisions d ON d.decision_id=h.decision_id",
                        "d.descriptor_json",
                        128,
                        " WHERE h.project_id=?1 AND (?2 IS NULL OR h.run_accession=?2)",
                    ),
                    (
                        "generation_shared_views",
                        "descriptor_json,view_identity_json",
                        512,
                        " WHERE project_id=?1",
                    ),
                ],
                params![self.project_id(), run],
            )?;
            total = total.checked_add(records).context("publication catalog estimate overflow")?;
            for sql in [
                "SELECT COALESCE(MAX(COALESCE(octet_length(inventory_json),0) + COALESCE(octet_length(artifacts_json),0)),0) + COALESCE(SUM(128 + length(generation_id)),0) FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
                "SELECT COALESCE(MAX(octet_length(binding_json)),0) + COALESCE(SUM(128 + length(binding_id)),0) FROM generation_input_bindings WHERE project_id=?1",
                "SELECT COALESCE(MAX(octet_length(request_json)),0) FROM scientific_requests WHERE project_id=?1",
                "SELECT COALESCE(MAX(bytes),0) FROM artifacts WHERE project_id=?1 AND kind='PREPROCESS_REPORT'",
                "SELECT COALESCE(MAX(f.bytes),0) FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id WHERE g.project_id=?1 AND g.state='COMMITTED' AND f.path GLOB '*.[jJ][sS][oO][nN]'",
            ] {
                if let Some(job) = &self.job { job.check(connection)?; }
                let bytes: i64 = connection.prepare_cached(sql)?.query_row([self.project_id()], |row| row.get(0))?;
                total = total.checked_add(bytes.try_into()?).context("publication catalog estimate overflow")?;
            }
            Ok((cohort, total))
        })?;
        self.check_job()?;
        GenerationMetadataPlan::from_encoded_with_memory_factor(
            cohort
                .checked_add(encoded)
                .context("publication catalog allowance overflow")?,
            memory_factor,
        )
    }
}

#[cfg(test)]
#[test]
fn publication_estimate_covers_every_current_catalog_column() -> Result<()> {
    let conn = crate::db::Connection::open_in_memory()?;
    conn.execute_batch(include_str!("../db/schema.sql"))?;
    for (table, columns) in PUBLICATION_COLUMNS {
        let mut query = conn.prepare(&format!("PRAGMA table_info({table})"))?;
        let names = query
            .query_map([], |row| row.get::<_, String>(1))?
            .collect::<rusqlite::Result<Vec<_>>>()?;
        assert_eq!(names.join(","), columns, "{table}");
    }
    Ok(())
}
