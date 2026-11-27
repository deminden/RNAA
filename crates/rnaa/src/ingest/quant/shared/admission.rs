//! Reconstitute source proof only after complete phase admission.
use super::*;

pub(super) fn find(
    ctx: StageCtx<'_>,
    lookup: &Lookup<'_>,
    index_group: &QuantIndexGroup,
) -> Result<Option<SharedResult>> {
    let StageCtx {
        project: ProjectCtx { db, .. },
        resources,
        fence,
    } = ctx;
    lookup.claim.find(
        db,
        resources,
        index_group.resident_overhead(),
        fence,
        |source| {
            let (source, _validation) = super::super::publication::reserve_shared(
                ctx,
                index_group,
                "shared_result.validate",
                ResourceRequest::compute(1, 0),
                source.suspend(fence)?,
            )?;
            Ok(rnaa_ingest::quant::shared_quant_matches(
                &source,
                lookup.request,
                lookup.digest,
                fence,
            )?
            .then_some(source))
        },
        Some(&|wait| {
            if wait.resource == "memory" {
                index_group.release_idle()?;
            }
            Ok(())
        }),
    )
}

impl CopySource {
    /// No decoded foreign proof or completed copy claim survives the final wait.
    pub fn suspend_publication(
        self,
        fence: &Fence<'_>,
    ) -> Result<rnaa_storage::shared_store::SuspendedSharedResult> {
        // The copy is complete. Its source still owns the process allowance
        // during the final verification and release of the decoded proof.
        drop(self.copy);
        self.source.suspend(fence)
    }
}
