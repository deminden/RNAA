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
    let mut guards = resources
        .reserve_bundle(
            vec![
                ("shared_result.source", source.metadata_request()),
                (phase, request),
            ],
            &|| {
                db.check_job()?;
                index_group.release_idle()?;
                Ok(())
            },
        )?
        .into_iter();
    let source = source.resume(guards.next().context("shared quant source claim missing")?)?;
    let work = guards.next().context("shared quant work claim missing")?;
    Ok((source, work))
}

impl SharedQuantReuse {
    /// Drop foreign metadata and completed copy work before readmitting the
    /// complete final phase. SRA source rechecks share this phase's CPU/memory;
    /// they must not perform a nested resource wait while copy holds capacity.
    pub fn admit_publication(
        self,
        db: &Database,
        source: &crate::ingest::source::Source,
        index_group: &QuantIndexGroup,
    ) -> Result<(SharedResult, ResourceReservation)> {
        let mut request = self.copy.snapshot().requested.clone();
        let verification = source.verification_request();
        request.cpu_threads = request.cpu_threads.max(verification.cpu_threads);
        request.memory_bytes = request
            .memory_bytes
            .checked_add(verification.memory_bytes)
            .context("shared quant publication memory overflow")?;
        let Self {
            source,
            copy,
            resources,
            ..
        } = self;
        // Suspending drops decoded proof before its allowance. Keep only bounded
        // identity/pin data while returning the completed copy allowance.
        let suspended = source.suspend()?;
        drop(copy);
        let mut guards = resources
            .reserve_bundle(
                vec![
                    ("shared_result.source", suspended.metadata_request()),
                    ("shared_result.publication", request),
                ],
                &|| {
                    db.check_job()?;
                    index_group.release_idle()?;
                    Ok(())
                },
            )?
            .into_iter();
        let source =
            suspended.resume(guards.next().context("shared quant source claim missing")?)?;
        let work = guards
            .next()
            .context("shared quant publication claim missing")?;
        Ok((source, work))
    }
}
