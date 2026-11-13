//! Reconstitute source proof only after complete phase admission.
use super::*;

pub(super) fn find(
    db: &Database,
    claim: &SharedResultClaim,
    request: &StageRequest<Value>,
    resources: &ExecutionResources,
    index_group: &QuantIndexGroup,
) -> Result<Option<SharedResult>> {
    claim.find_mapped(
        db,
        resources,
        &|source| {
            let (source, _validation) = reserve(
                db,
                resources,
                index_group,
                source,
                "shared_result.validate",
                ResourceRequest {
                    cpu_threads: 1,
                    ..Default::default()
                },
            )?;
            Ok(validate(&source, request)?.then_some(source))
        },
        &|| {
            index_group.release_idle()?;
            Ok(())
        },
    )
}

pub(super) fn reserve(
    db: &Database,
    resources: &ExecutionResources,
    index_group: &QuantIndexGroup,
    source: SharedResult,
    phase: &str,
    request: ResourceRequest,
) -> Result<(SharedResult, ResourceReservation)> {
    let source = source.suspend()?;
    let mut guards = super::super::publication::reserve(
        db,
        resources,
        index_group,
        vec![
            ("shared_result.source", source.metadata_request()),
            (phase, request),
        ],
    )?
    .into_iter();
    let source = source.resume(guards.next().context("shared quant source claim missing")?)?;
    let work = guards.next().context("shared quant work claim missing")?;
    Ok((source, work))
}

impl SharedQuantReuse {
    /// No decoded foreign proof or completed copy claim survives the final wait.
    pub fn suspend_publication(self) -> Result<rnaa_core::shared_store::SuspendedSharedResult> {
        let source = self.source.suspend()?;
        drop(self.copy);
        Ok(source)
    }
}
