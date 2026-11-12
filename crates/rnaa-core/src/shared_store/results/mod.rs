//! Cross-project discovery uses immutable project generations, not loose blobs.
mod claim;
mod source;
#[cfg(test)]
mod tests;
use super::*;
use crate::{fingerprint::StageRequest, generations::OutputGroup};
pub use claim::SharedResultClaim;
use serde_json::Value;
pub use source::SharedResult;

impl SharedStore {
    /// Discovery rows may point to unavailable/retired sources; this is not a
    /// count of verified reusable payloads or an ownership reference.
    pub fn indexed_result_candidates(&self) -> Result<u64> {
        Ok(self
            .connection()?
            .query_row("SELECT COUNT(*) FROM shared_results", [], |row| {
                read_u64(row, 0)
            })?)
    }

    /// Index a committed generation. This is only discovery: every consumer must
    /// independently verify its request, complete inventory and source lineage.
    /// No payload ownership is added by this row; project retirement makes it a miss.
    pub fn register_result(
        &self,
        db: &Database,
        head: &crate::generations::GenerationHead,
    ) -> Result<()> {
        let source = Database::open_result_source(db.path(), db.project_id(), None)?;
        if source
            .committed_generation_head(&head.generation_id)?
            .as_ref()
            != Some(head)
        {
            bail!("shared result index requires the exact committed generation");
        }
        let request = source
            .scientific_request(&head.request_sha256)?
            .context("shared result has no complete scientific request")?;
        if request.stage != head.stage {
            bail!("shared result stage differs from its scientific request");
        }
        self.index_result_head(db, head)
    }

    fn index_result_head(
        &self,
        db: &Database,
        head: &crate::generations::GenerationHead,
    ) -> Result<()> {
        self.connection()?.execute(
            "INSERT INTO shared_results(output_group,stage,request_sha256,project_db,project_id,generation_id,created_at)
             VALUES(?1,?2,?3,?4,?5,?6,?7) ON CONFLICT DO NOTHING",
            params![head.output_group.as_str(),head.stage,head.request_sha256,
                fs::canonicalize(db.path())?.to_string_lossy(),db.project_id(),head.generation_id,now_rfc3339()])?;
        Ok(())
    }

    pub fn claim_result(
        &self,
        group: OutputGroup,
        request: &StageRequest<Value>,
        db: &Database,
        timeout: Duration,
    ) -> Result<SharedResultClaim> {
        claim::acquire(self, group, request, db, timeout, &|| Ok(()))
    }
    pub fn claim_result_with_wait(
        &self,
        group: OutputGroup,
        request: &StageRequest<Value>,
        db: &Database,
        timeout: Duration,
        on_wait: &impl Fn() -> Result<()>,
    ) -> Result<SharedResultClaim> {
        claim::acquire(self, group, request, db, timeout, on_wait)
    }
}
