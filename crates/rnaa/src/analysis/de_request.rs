//! Bound current DE metadata/native design and release it before phase waits.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths, ReferenceBundle, RunRecord,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
    util::json_size_checked,
};
use rnaa_stages::{
    analysis_request::{AnalysisRequest, DeOptions, FrozenAnalysisRequest},
    corr::MetadataInputPlan,
    design::CorrelationModelLimits,
};
use std::path::Path;
const BASE: u64 = 64 * 1024 * 1024;
#[derive(Clone, Copy)]
pub(super) struct Shape {
    pub samples: usize,
    pub pooling: usize,
}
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
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    source: &ManifestArtifact,
    runs: &[RunRecord],
    eligibility: &crate::quality::Snapshot,
    check: &impl Fn() -> Result<()>,
) -> Result<Overhead> {
    let mut bytes = u128::from(json_size_checked(&(config, reference, source), check)?)
        + u128::from(eligibility.request_encoded_bound(check)?);
    let mut observations = source.bytes;
    for run in runs {
        check()?;
        let dir = paths.quant_run_dir(&run.run_accession, &config.quant.engine);
        let provenance = if dir.join("rnaa_quant_import.json").exists() {
            dir.join("rnaa_quant_import.json")
        } else {
            dir.join("rnaa_quant_manifest.json")
        };
        observations = observations
            .checked_add(std::fs::metadata(&provenance)?.len())
            .context("DE observations overflow")?;
        // Measure the actual JSON spelling/escaping of every prospective role.
        // Maximal byte counters cover a source growing before witness capture;
        // changed observation sizes are rejected before retaining cache evidence.
        for (role, path, scientific) in [
            (
                format!("ABUNDANCE:{}", run.run_accession),
                dir.join("abundance.tsv"),
                true,
            ),
            (
                format!("QUANT_PROVENANCE:{}", run.run_accession),
                provenance,
                false,
            ),
        ] {
            let witness = ManifestArtifact {
                kind: role,
                path: path.display().to_string(),
                checksum_type: "sha256".into(),
                checksum: "0".repeat(64),
                bytes: u64::MAX,
            };
            bytes = bytes
                .checked_add(json_size_checked(&witness, check)? as u128)
                .context("DE witness encoding overflow")?;
            if scientific {
                bytes = bytes
                    .checked_add(json_size_checked(
                        &rnaa_core::fingerprint::InputIdentity::from(&witness),
                        check,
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
    contrasts: &[rnaa_core::ContrastSpec],
    overhead: Overhead,
    maximum: u64,
    check: &impl Fn() -> Result<()>,
) -> Result<Plan> {
    CorrelationModelLimits {
        max_expansion_bytes: maximum,
    }
    .validate_source(&config.deseq2.design)?;
    let samples =
        input.sample_plan_checked(&config.deseq2.design, contrasts, &config.metadata, check)?;
    let shape = Shape {
        samples: samples.samples.len(),
        pooling: samples.samples.iter().filter(|s| s.runs.len() > 1).count(),
    };
    let (headers, rows) = samples.model_table_checked(check)?;
    let metadata = rnaa_core::metadata::FrozenMetadata::resolve(
        &headers,
        &rows,
        &config.deseq2.design,
        &config.metadata,
    )?;
    let model = CorrelationModelLimits {
        max_expansion_bytes: maximum,
    }
    .preflight(&config.deseq2.design, &metadata, shape.samples, check)?;
    let level = metadata
        .columns
        .values()
        .filter_map(|column| match column {
            rnaa_core::metadata::FrozenColumn::Factor { values, .. } => {
                values.iter().map(|v| v.len() as u128).max()
            }
            _ => None,
        })
        .max()
        .unwrap_or(0);
    let n = shape.samples as u128;
    let c = contrasts.len() as u128;
    let columns = model.columns_bound as u128;
    let contrast_encoded = json_size_checked(contrasts, check)? as u128;
    let membership = samples.membership();
    let metadata_encoded = json_size_checked(&(&membership, &metadata.columns), check)? as u128;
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
        let native = (input.memory_bytes() as u128)
            .checked_add((model.memory_bytes as u128).checked_mul(4)?)?
            .checked_add((overhead.encoded as u128).checked_mul(64)?)?
            .checked_add(contrast.checked_mul(32)?)?;
        let memory = native
            .checked_add(work.checked_mul(128)?)?
            .checked_add(BASE as u128)?;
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
pub(super) fn cache_safe(
    input: &MetadataInputPlan,
    config: &ProjectConfig,
    contrasts: &[rnaa_core::ContrastSpec],
    overhead: Overhead,
    check: &impl Fn() -> Result<()>,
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
    match plan(input, config, contrasts, overhead, BASE, check) {
        Ok(plan) => Ok(plan.cache_memory <= BASE),
        Err(_) => {
            check()?;
            Ok(false)
        }
    }
}
/// What a DE request is built from: the filtered sample sheet, settings,
/// contrasts, the measured overhead and the private work file.
pub(super) struct RequestInputs<'a> {
    pub input_path: &'a Path,
    pub config: &'a ProjectConfig,
    pub contrasts: &'a [rnaa_core::ContrastSpec],
    pub overhead: Overhead,
    pub work: &'a Path,
}

pub(super) fn prepare(
    inputs: RequestInputs<'_>,
    resources: &ExecutionResources,
    db: &Database,
    build: impl FnOnce(&MetadataInputPlan) -> Result<AnalysisRequest<DeOptions>>,
    reconcile: impl FnOnce(&AnalysisRequest<DeOptions>) -> Result<Option<(u64, u64)>>,
) -> Result<Prepared> {
    let RequestInputs {
        input_path,
        config,
        contrasts,
        overhead,
        work,
    } = inputs;
    let inspection = resources.reserve(
        "request-inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: BASE,
            ..Default::default()
        },
        &|| db.check_job(),
    )?;
    let input = MetadataInputPlan::capture_checked(input_path, None, &|| db.check_job())?;
    drop(inspection);
    let planning = resources.reserve(
        "request-plan",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: input
                .memory_bytes()
                .checked_add(
                    overhead
                        .encoded
                        .checked_mul(64)
                        .context("DE overhead overflow")?,
                )
                .and_then(|n| n.checked_add(BASE))
                .context("DE planning memory overflow")?,
            ..Default::default()
        },
        &|| db.check_job(),
    )?;
    let plan = plan(
        &input,
        config,
        contrasts,
        overhead,
        resources.limits().memory_bytes,
        &|| db.check_job(),
    )?;
    drop(planning);
    let preparation = resources.reserve(
        "request-prepare",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: plan.memory,
            disks: vec![DiskRequest {
                path: work
                    .parent()
                    .context("DE private work has no parent")?
                    .into(),
                bytes: plan
                    .work_bytes
                    .checked_add(overhead.observations)
                    .and_then(|n| n.checked_add(input.source().bytes))
                    .context("DE work disk overflow")?,
            }],
        },
        &|| db.check_job(),
    )?;
    let request = build(&input)?;
    if json_size_checked(&request, &|| db.check_job())? > plan.work_bytes {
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
    if let Some(result) = reconcile(&request)? {
        return Ok(Prepared::Reused(result));
    }
    let frozen = request.freeze_checked(work, plan.work_bytes, &|| db.check_job())?;
    drop(preparation);
    Ok(Prepared::Fresh {
        frozen,
        shape: plan.shape,
    })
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
