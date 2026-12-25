//! Bound current DE metadata/native design and release it before phase waits.
use super::Cohort;
use crate::analysis::{de_inputs::Shape, reuse::AnalysisReuse, shared_de};
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, bail};
use rnaa_analysis::design::CorrelationModelLimits;
use rnaa_stages::{
    analysis_request::{AnalysisRequest, DeOptions, FrozenAnalysisRequest},
    corr::MetadataInputPlan,
};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig, ProjectPaths, generations::OutputGroup, jobs::JobStage,
    resources::ResourceRequest, util::json_size_checked,
};
const BASE: u64 = 64 * 1024 * 1024;
#[derive(Clone, Copy)]
pub(super) struct Overhead {
    encoded: u64,
    observations: u64,
}
struct Plan {
    shape: Shape,
    memory: u64,
    cache_memory: u64,
    work_bytes: u64,
}

/// Includes borrowed configuration/cohort observations and every physical witness.
pub(super) fn overhead(
    paths: &ProjectPaths,
    cohort: &Cohort,
    fence: &Fence<'_>,
) -> Result<Overhead> {
    let config = &cohort.currency.config;
    let reference = &cohort.currency.reference;
    let source = &cohort.metadata_source;
    let mut bytes = u128::from(json_size_checked(&(config, reference, source), fence)?)
        + u128::from(cohort.currency.eligibility.request_encoded_bound(fence)?);
    let mut observations = source.bytes;
    for run in &cohort.runs {
        fence.check()?;
        let dir = paths.quant_run_dir(&run.run_accession);
        let [abundance, provenance] =
            rnaa_stages::abundance::run_input_paths(&dir, &run.run_accession);
        observations = observations
            .checked_add(std::fs::metadata(&provenance.1)?.len())
            .context("DE observations overflow")?;
        let unique = dir.join(rnaa_storage::QuantArtifacts::UNIQUE_COUNTS);
        let unique = unique.exists().then(|| {
            let role = rnaa_stages::abundance::UNIQUE_ROLE;
            ((format!("{role}{}", run.run_accession), unique), true)
        });
        // Measure the actual JSON spelling/escaping of every prospective role.
        // Maximal byte counters cover a source growing before witness capture;
        // changed observation sizes are rejected before retaining cache evidence.
        for ((role, path), scientific) in [(abundance, true), (provenance, false)]
            .into_iter()
            .chain(unique)
        {
            let witness = ManifestArtifact::from_sha256(&role, &path, "0".repeat(64), u64::MAX);
            bytes = bytes
                .checked_add(json_size_checked(&witness, fence)? as u128)
                .context("DE witness encoding overflow")?;
            if scientific {
                bytes = bytes
                    .checked_add(json_size_checked(
                        &rnaa_storage::fingerprint::InputIdentity::from(&witness),
                        fence,
                    )? as u128)
                    .context("DE science encoding overflow")?;
            }
        }
    }
    Ok(Overhead {
        encoded: bytes
            .try_into()
            .context("DE request overhead exceeds byte accounting")?,
        observations,
    })
}
fn plan(
    input: &MetadataInputPlan,
    config: &ProjectConfig,
    contrasts: &[rnaa_storage::ContrastSpec],
    overhead: Overhead,
    maximum: u64,
    fence: &Fence<'_>,
) -> Result<Plan> {
    let limits = CorrelationModelLimits {
        max_expansion_bytes: maximum,
    };
    limits.validate_source(&config.deseq2.design)?;
    let samples =
        input.sample_plan_checked(&config.deseq2.design, contrasts, &config.metadata, fence)?;
    let shape = Shape {
        samples: samples.samples.len(),
        pooling: samples.samples.iter().filter(|s| s.runs.len() > 1).count(),
    };
    let (headers, rows) = samples.model_table_checked(fence)?;
    let metadata = rnaa_storage::metadata::FrozenMetadata::resolve(
        &headers,
        &rows,
        &config.deseq2.design,
        &config.metadata,
    )?;
    let model = limits.preflight(&config.deseq2.design, &metadata, shape.samples, fence)?;
    let reduced_memory = config
        .deseq2
        .reduced_design
        .as_deref()
        .map(|reduced| limits.preflight(reduced, &metadata, shape.samples, fence))
        .transpose()?
        .map_or(0, |estimate| estimate.memory_bytes);
    let level = metadata
        .columns
        .values()
        .filter_map(|column| match column {
            rnaa_storage::metadata::FrozenColumn::Factor { values, .. } => {
                values.iter().map(|v| v.len() as u128).max()
            }
            _ => None,
        })
        .max()
        .unwrap_or(0);
    let n = shape.samples as u128;
    let c = contrasts.len() as u128;
    let columns = model.columns_bound as u128;
    let contrast_encoded = json_size_checked(contrasts, fence)? as u128;
    let membership = samples.membership();
    let metadata_encoded = json_size_checked(&(&membership, &metadata.columns), fence)? as u128;
    let calculate = || -> Option<(u128, u128, u128)> {
        let contrast = contrast_encoded
            .checked_mul(16)?
            .checked_add(
                c.checked_mul(n)?
                    .checked_mul(level.checked_add(128)?)?
                    .checked_mul(8)?,
            )?
            .checked_add(c.checked_mul(columns)?.checked_mul(128)?)?;
        let work = (64 * 1024_u128)
            .checked_add(metadata_encoded.checked_mul(4)?)?
            .checked_add((overhead.encoded as u128).checked_mul(2)?)?
            .checked_add(contrast)?
            .checked_add(
                columns.checked_mul(
                    n.checked_mul(64)?
                        .checked_add((model.coefficient_name_bytes_bound as u128).checked_mul(8)?)?
                        .checked_add(256)?,
                )?,
            )?;
        // Bound live row tables, model construction and canonical hashing,
        // alongside input witnesses and contrast allocations. The file is
        // streamed under its separate worst-case JSON encoding limit.
        let native = (input.memory_bytes() as u128)
            .checked_add(
                (u128::from(model.memory_bytes) + u128::from(reduced_memory)).checked_mul(4)?,
            )?
            .checked_add((overhead.encoded as u128).checked_mul(64)?)?
            .checked_add(contrast.checked_mul(32)?)?;
        let memory = native.checked_add(BASE as u128)?;
        Some((memory, native, work))
    };
    let (memory, cache_memory, work_bytes) =
        calculate().context("DE request preparation bound overflow")?;
    Ok(Plan {
        shape,
        memory: memory.try_into()?,
        cache_memory: cache_memory.try_into()?,
        work_bytes: work_bytes.try_into()?,
    })
}
/// Small healthy cache proofs keep their existing no-pool behavior. Larger native
/// models are built only in prepare(), under a measured shared reservation.
fn cache_safe(
    input: &MetadataInputPlan,
    config: &ProjectConfig,
    contrasts: &[rnaa_storage::ContrastSpec],
    overhead: Overhead,
    fence: &Fence<'_>,
) -> Result<bool> {
    if overhead
        .observations
        .checked_add(input.source().bytes)
        .is_none_or(|n| n > 256 * 1024)
    {
        return Ok(false);
    }
    if input
        .memory_bytes()
        .checked_add(overhead.encoded.saturating_mul(64))
        .is_none_or(|n| n > BASE)
    {
        return Ok(false);
    }
    match plan(input, config, contrasts, overhead, BASE, fence) {
        Ok(plan) => Ok(plan.cache_memory <= BASE),
        Err(_) => {
            fence.check_now()?;
            Ok(false)
        }
    }
}
pub(super) fn prepare(
    ctx: StageCtx<'_>,
    cohort: &Cohort,
    overhead: Overhead,
    resident_bytes: u64,
    has_history: bool,
) -> Result<Prepared> {
    let StageCtx {
        project: ProjectCtx { paths, config, .. },
        resources,
        fence,
    } = ctx;
    let input = &cohort.samplesheet;
    let baseline = BASE
        .checked_add(resident_bytes)
        .context("DE request process memory overflow")?;
    let planning = resources.reserve(
        "request-plan",
        ResourceRequest::compute(
            1,
            input
                .memory_bytes()
                .checked_add(
                    overhead
                        .encoded
                        .checked_mul(64)
                        .context("DE overhead overflow")?,
                )
                .and_then(|n| n.checked_add(baseline))
                .context("DE planning memory overflow")?,
        ),
        fence,
    )?;
    let plan = plan(
        input,
        config,
        &cohort.contrasts,
        overhead,
        resources.limits().memory_bytes,
        fence,
    )?;
    drop(planning);
    // Historical reuse can decode earlier manifests and descriptors in the
    // same phase. Keep their previous allowance until they are sized directly.
    let memory = if has_history {
        plan.work_bytes
            .checked_mul(128)
            .and_then(|bytes| bytes.checked_add(plan.memory))
            .context("DE historical request memory overflow")?
    } else {
        plan.memory
    };
    let preparation = resources.reserve(
        "request-prepare",
        ResourceRequest::on_disk(
            1,
            memory
                .checked_add(resident_bytes)
                .context("DE request preparation memory overflow")?,
            cohort.work.path().into(),
            plan.work_bytes
                .checked_add(overhead.observations)
                .and_then(|n| n.checked_add(input.source().bytes))
                .context("DE work disk overflow")?,
        ),
        fence,
    )?;
    let request = cohort.request(paths, fence)?;
    if json_size_checked(&request, fence)? > plan.work_bytes {
        bail!("DE request exceeds its admitted encoding bound");
    }
    let observations = request
        .inputs
        .iter()
        .filter(|f| {
            matches!(f.kind.as_str(), "SAMPLESHEET" | "SAMPLESHEET_SOURCE")
                || f.kind.starts_with("QUANT_PROVENANCE:")
        })
        .try_fold(0u64, |n, f| {
            n.checked_add(f.bytes)
                .context("DE observation total overflow")
        })?;
    if observations
        > overhead
            .observations
            .checked_add(input.source().bytes)
            .context("DE observation bound overflow")?
    {
        bail!("DE metadata grew during request preparation");
    }
    if has_history && let Some(result) = cohort.reconcile_request(ctx.project, &request, fence)? {
        return Ok(Prepared::Reused(result));
    }
    let frozen = request.freeze_checked(
        &cohort.work.path().join("analysis_request.json"),
        plan.work_bytes,
        fence,
    )?;
    drop(preparation);
    Ok(Prepared::Fresh {
        frozen,
        shape: plan.shape,
    })
}

impl Cohort {
    pub(super) fn reconcile_current(
        &self,
        ctx: ProjectCtx<'_>,
        overhead: Overhead,
        fence: &Fence<'_>,
    ) -> Result<Option<(u64, u64)>> {
        if !cache_safe(
            &self.samplesheet,
            ctx.config,
            &self.contrasts,
            overhead,
            fence,
        )? {
            return Ok(None);
        }
        self.reconcile_request(ctx, &self.request(ctx.paths, fence)?, fence)
    }

    fn reconcile_request(
        &self,
        ctx: ProjectCtx<'_>,
        request: &AnalysisRequest<DeOptions>,
        fence: &Fence<'_>,
    ) -> Result<Option<(u64, u64)>> {
        let ProjectCtx { paths, db, .. } = ctx;
        AnalysisReuse {
            paths,
            db,
            currency: &self.currency,
            runs: &self.runs,
            group: OutputGroup::De,
            contrasts: (self.stage == JobStage::Deseq2.as_str())
                .then_some(self.contrasts.as_slice()),
            fence,
        }
        .reconcile(
            request,
            |paths| shared_de::output_contract(&paths.de_project_dir(db.project_id()), &self.data),
            None,
            None,
        )
    }
}
pub(super) enum Prepared {
    Reused((u64, u64)),
    Fresh {
        frozen: FrozenAnalysisRequest<DeOptions>,
        shape: Shape,
    },
}

#[cfg(test)]
mod tests;
