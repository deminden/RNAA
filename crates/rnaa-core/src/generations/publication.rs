//! Publication planning uses scalar catalog lengths and a bounded file inventory.
use super::*;
use crate::resources::ResourceReservation;
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PublicationPayloadPlan {
    pub encoded_bytes: u64,
    pub files: u64,
    fingerprint: String,
}

impl Generation {
    /// Called under the fixed 64 MiB inspection claim. Correlation produces a
    /// fixed set of tables, rather than a file per gene; refuse unexpected trees
    /// before retaining more than 4096 file/path witnesses.
    pub fn publication_payload_plan(&self) -> Result<PublicationPayloadPlan> {
        let limits = GenerationInspectionLimits {
            max_json_bytes: 16 * 1024 * 1024,
            max_tree_entries: 4096,
            max_catalog_rows: 4096,
            max_tree_depth: 64,
            config_file_bytes: None,
        };
        let files =
            inventory::collect_payload(&self.head.payload_path, false, Some(limits), &|| {
                self.db.check_job()
            })?;
        let encoded =
            crate::util::serialize_json_checked(&files, Some(limits.max_json_bytes), &|| {
                self.db.check_job()
            })?;
        Ok(PublicationPayloadPlan {
            encoded_bytes: encoded.len() as u64,
            files: files.len() as u64,
            fingerprint: hex::encode(Sha256::digest(encoded.as_bytes())),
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
        let owner = &reservation.snapshot().owner;
        if owner.attempt_id != self.head.attempt_id
            || owner.project_root
                != fs::canonicalize(self.db.path().parent().context("project has no root")?)?
            || !(owner.stage == self.head.stage
                || owner.stage.starts_with(&format!("{}.", self.head.stage)))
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
        // Unlike export inspection, publication must also inspect historical
        // counts not reachable from either current analysis head. Scalar maxima
        // below cover them without materializing a recursive reachability set.
        let base = GenerationMetadataPlan::from_encoded(self.cohort_metadata_bytes()?)?;
        self.check_job()?;
        let encoded: u64 = self.read(|connection| {
            let mut total = 0_u64;
            for table in ["artifacts", "reference_selection", "eligibility_heads", "retained_inputs", "generation_pruned_files", "generation_binding_pruning", "file_trash"] {
                if let Some(job) = &self.job { job.check(connection)?; }
                let mut columns = connection.prepare(&format!("PRAGMA table_info({table})"))?;
                let columns = columns.query_map([], |row| row.get::<_, String>(1))?.collect::<std::result::Result<Vec<_>, _>>()?;
                let sizes = columns.iter().map(|c| format!("COALESCE(octet_length({c}),0)")).collect::<Vec<_>>().join(" + ");
                let bytes: i64 = connection.query_row(&format!("SELECT COALESCE(SUM(128 + {sizes}),0) FROM {table}"), [], |row| row.get(0))?;
                total = total.checked_add(bytes.try_into()?).context("publication catalog estimate overflow")?;
            }
            for sql in [
                "SELECT COALESCE(SUM(128 + octet_length(d.descriptor_json)),0) FROM eligibility_heads h JOIN eligibility_decisions d ON d.decision_id=h.decision_id WHERE h.project_id=?1",
                "SELECT COALESCE(MAX(COALESCE(octet_length(inventory_json),0) + COALESCE(octet_length(artifacts_json),0)),0) + COALESCE(SUM(128 + length(generation_id)),0) FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
                "SELECT COALESCE(MAX(octet_length(binding_json)),0) + COALESCE(SUM(128 + length(binding_id)),0) FROM generation_input_bindings WHERE project_id=?1",
                "SELECT COALESCE(MAX(octet_length(request_json)),0) FROM scientific_requests WHERE project_id=?1",
                "SELECT COALESCE(MAX(octet_length(descriptor_json)),0) FROM generation_lineage_imports WHERE project_id=?1",
                "SELECT COALESCE(MAX(bytes),0) FROM artifacts WHERE project_id=?1 AND kind='PREPROCESS_REPORT'",
                "SELECT COALESCE(MAX(f.bytes),0) FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id WHERE g.project_id=?1 AND g.state='COMMITTED' AND f.path GLOB '*.[jJ][sS][oO][nN]'",
            ] {
                if let Some(job) = &self.job { job.check(connection)?; }
                let bytes: i64 = connection.query_row(sql, [self.project_id()], |row| row.get(0))?;
                total = total.checked_add(bytes.try_into()?).context("publication catalog estimate overflow")?;
            }
            // Active-artifact inspection resolves optional operational views
            // against their unchanged original generation authority.
            if super::retained_views::catalog::table_exists(connection)? {
                let views:i64=connection.query_row("SELECT COALESCE(SUM(512+octet_length(descriptor_json)+COALESCE(octet_length(view_identity_json),0)),0) FROM generation_shared_views WHERE project_id=?1",[self.project_id()],|row|row.get(0))?;
                total=total.checked_add(views.try_into()?).context("publication shared-view estimate overflow")?;
            }
            Ok(total)
        })?;
        self.check_job()?;
        base.with_additional_metadata(encoded)
    }
}
