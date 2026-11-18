//! Admit metadata and complete reader work without retaining decoded plans or
//! project/blob exclusions through a capacity wait.
use super::{MIB, Request, Selection, inspection};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    generations::representations::RepresentationReadSession,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};
use std::{
    sync::Arc,
    time::{Duration, Instant},
};

pub(super) struct Admitted {
    pub db: Database,
    pub work: Arc<ResourceReservation>,
    pub reader: Option<RepresentationReadSession>,
    pub plan: inspection::Plan,
}
pub(super) fn admit(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    resources: &ExecutionResources,
) -> Result<Option<Admitted>> {
    let check = || db.check_job();
    let mut metadata = if matches!(request.selection, Selection::Transcripts) {
        db.quant_metadata_plan()?
    } else {
        db.analysis_metadata_plan_with_cohort(request.require_current_cohort)?
    };
    if request.require_current_cohort {
        metadata = metadata.with_config_file(&paths.config_path)?;
    }
    let representation = db.representation_read_metadata_plan()?;
    let memory = metadata
        .memory_bytes
        .checked_add(
            representation
                .map(|p| p.request().memory_bytes)
                .unwrap_or(0),
        )
        .context("export and representation metadata size overflow")?;
    let bounded = db.with_inspection_limits(metadata.limits)?;
    let inspect = Arc::new(resources.reserve(
        "inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: memory,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 4 * MIB,
            }],
        },
        &check,
    )?);
    let reader = if let Some(plan) = representation {
        let Some(reader) = bounded.representation_read_session(plan, inspect.clone(), &check)?
        else {
            return Ok(None);
        };
        Some(reader)
    } else {
        None
    };
    let plan = inspection::capture(paths, &bounded, config, request, memory, reader.as_ref())?;
    let fingerprint = plan.fingerprint()?;
    let converted = !plan.representations.is_empty();
    let write_request = plan.resources.clone();
    let frame_memory = rnaa_core::util::json_size_checked(&write_request, &check)?
        .checked_mul(32)
        .and_then(|m| m.checked_add(64 * 1024))
        .context("export request frame size overflow")?;
    // The request and fixed-size fingerprint survive, rather than scientific
    // rows, decoded manifests or read pins. Resize the same reservation so an
    // exactly fitting write claim does not deadlock against a second wait claim.
    drop(plan);
    drop(reader);
    let work = if converted {
        resize_for_write(
            inspect,
            paths,
            frame_memory,
            &write_request,
            resources,
            request.stage,
            &check,
        )?
    } else {
        // Ordinary exports retain their original no-reservation capacity wait.
        // This fixed three-destination request has no decoded representation data.
        drop(inspect);
        resources.reserve("write", write_request.clone(), &check)?
    };
    let work = Arc::new(work);
    let reader = if let Some(plan) = representation {
        let Some(reader) = bounded.representation_read_session(plan, work.clone(), &check)? else {
            return Ok(None);
        };
        Some(reader)
    } else {
        None
    };
    let plan = inspection::capture(paths, &bounded, config, request, memory, reader.as_ref())?;
    if plan.resources != write_request || plan.fingerprint()? != fingerprint {
        bail!("export inspection changed during resource admission; retry");
    }
    Ok(Some(Admitted {
        db: bounded,
        work,
        reader,
        plan,
    }))
}
pub(super) fn wait(
    paths: &ProjectPaths,
    db: &Database,
    resources: &ExecutionResources,
    started: Instant,
) -> Result<()> {
    let check = || db.check_job();
    let _work = resources.reserve(
        "reader-wait",
        ResourceRequest {
            cpu_threads: 0,
            memory_bytes: 64 * 1024,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 64 * 1024,
            }],
        },
        &check,
    )?;
    check()?;
    if started.elapsed() >= resources.timeout() {
        bail!("export source remains busy; retry");
    }
    std::thread::sleep(Duration::from_millis(50));
    check()
}

pub(super) fn wait_blob(
    paths: &ProjectPaths,
    db: &Database,
    resources: &ExecutionResources,
    key: rnaa_core::generations::representations::RepresentationReadWait,
    mut work: ResourceReservation,
    started: Instant,
) -> Result<()> {
    let check = || db.check_job();
    let mut request = key.request();
    request.disks.push(DiskRequest {
        path: paths.root.clone(),
        bytes: 64 * 1024,
    });
    if work.try_resize(request)?.is_some() {
        bail!("export could not release full capacity before its blob wait");
    }
    tracing::info!(stage=%work.snapshot().owner.stage,"waiting for representation reader exclusion");
    loop {
        check()?;
        if key.available(&check)? {
            return Ok(());
        }
        if started.elapsed() >= resources.timeout() {
            bail!("export representation blob remains busy; retry");
        }
        std::thread::sleep(Duration::from_millis(25));
    }
}

/// Shrink the inspection claim to the request frame, then grow the same
/// reservation to the write claim, so an exactly fitting write cannot
/// deadlock against a second waiting claim.
fn resize_for_write(
    inspect: Arc<ResourceReservation>,
    paths: &ProjectPaths,
    frame_memory: u64,
    write_request: &ResourceRequest,
    resources: &ExecutionResources,
    stage: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<ResourceReservation> {
    let mut work = Arc::try_unwrap(inspect).map_err(|_| {
        anyhow::anyhow!("export inspection retained metadata or project exclusion before waiting")
    })?;
    if frame_memory > work.snapshot().requested.memory_bytes {
        bail!("export resource request exceeds its admitted metadata envelope");
    }
    if work
        .try_resize(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: frame_memory,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 64 * 1024,
            }],
        })?
        .is_some()
    {
        bail!("export request frame could not release its compute allowance");
    }
    let started = Instant::now();
    let mut announced = false;
    loop {
        check()?;
        let wait = work.try_resize(write_request.clone())?;
        check()?;
        let Some(wait) = wait else { break };
        if started.elapsed() >= resources.timeout() {
            bail!(
                "resource admission timed out waiting for {}: requested {}, available {}, live reservations {}",
                wait.resource,
                wait.requested,
                wait.available,
                wait.live_reservations
            );
        }
        if !announced {
            tracing::info!(
                stage = %format!("{}.write", stage),
                resource = wait.resource,
                requested = wait.requested,
                available = wait.available,
                live_reservations = wait.live_reservations,
                "waiting for shared resource capacity"
            );
            announced = true;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    Ok(work)
}
