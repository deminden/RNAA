//! Converted scientific input is reacquired separately for inspection/execution.
//! Only a request frame and fingerprints survive a capacity or blob wait.
use super::RequestSource;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    AdjustedMatrix, Database, ProjectPaths,
    generations::representations::{RepresentationReadOutcome, RepresentationReadWait},
    metadata::MetadataConfig,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};
use rnaa_stages::{
    corr::{
        AdjustmentPlan, adjust_matrix_read_source_with_plan_checked,
        preflight_adjustment_read_source_checked,
    },
    format_conversion::projection,
    matrix_source::MatrixSource,
};
use std::{
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
#[cfg(test)]
mod tests;

enum Outcome {
    Original,
    Complete(AdjustedMatrix),
    Busy(RepresentationReadWait, ResourceReservation),
}

pub(super) fn try_adjust(
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    source: &RequestSource<'_>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<Option<AdjustedMatrix>> {
    // Retain the non-decoded frozen header and the existing 256 KiB job-query
    // cache/connection while full decoder/model claims are released. This is a
    // conservative admission allowance, not a measured RSS ceiling.
    let header = match source {
        RequestSource::Frozen(request) => {
            rnaa_core::util::json_size_checked(request.inputs(), &|| db.check_job())?
        }
        #[cfg(test)]
        RequestSource::Resident(request) => {
            rnaa_core::util::json_size_checked(request, &|| db.check_job())?
        }
    };
    let control = header
        .checked_mul(32)
        .and_then(|n| n.checked_add(1024 * 1024))
        .context("converted adjustment retained control memory overflow")?;
    let mut first_blob_wait = None;
    loop {
        let job = Attempt {
            resources,
            matrix,
            sheet,
            source,
            schema,
            paths,
            db,
        };
        match attempt(&job, control)? {
            Outcome::Original => return Ok(None),
            Outcome::Complete(result) => return Ok(Some(result)),
            Outcome::Busy(key, mut work) => {
                let started = *first_blob_wait.get_or_insert_with(Instant::now);
                let mut request = key.request();
                request.memory_bytes = request
                    .memory_bytes
                    .checked_add(control)
                    .context("converted blob-wait memory overflow")?;
                request.disks.push(DiskRequest {
                    path: paths.root.clone(),
                    bytes: 64 * 1024,
                });
                if work.try_resize(request)?.is_some() {
                    bail!("converted adjustment could not release full work before blob wait");
                }
                tracing::info!(
                    stage = "corr.adjust-converted",
                    "waiting for representation reader exclusion"
                );
                loop {
                    db.check_job()?;
                    if key.available(&|| db.check_job())? {
                        break;
                    }
                    if started.elapsed() >= resources.timeout() {
                        bail!("correlation representation blob remains busy; retry");
                    }
                    std::thread::sleep(Duration::from_millis(25));
                }
                drop(work);
            }
        }
    }
}

fn unwrap(work: Arc<ResourceReservation>) -> Result<ResourceReservation> {
    Arc::try_unwrap(work).map_err(|_| {
        anyhow::anyhow!(
            "converted adjustment retained decoded proof or project exclusion before waiting"
        )
    })
}

fn readmit(
    mut work: ResourceReservation,
    request: ResourceRequest,
    resources: &ExecutionResources,
    paths: &ProjectPaths,
    db: &Database,
    control: u64,
) -> Result<Arc<ResourceReservation>> {
    let check = || db.check_job();
    let frame = rnaa_core::util::json_size_checked(&request, &check)?
        .checked_mul(32)
        .and_then(|n| n.checked_add(64 * 1024))
        .and_then(|n| n.checked_add(control))
        .context("converted adjustment request frame overflow")?;
    if frame > work.snapshot().requested.memory_bytes {
        bail!("converted adjustment request frame exceeds its metadata allowance");
    }
    if work
        .try_resize(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: frame,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 64 * 1024,
            }],
        })?
        .is_some()
    {
        bail!("converted adjustment could not release inspection resources");
    }
    let started = Instant::now();
    let mut announced = false;
    loop {
        check()?;
        let wait = work.try_resize(request.clone())?;
        check()?;
        let Some(wait) = wait else {
            return Ok(Arc::new(work));
        };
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
                stage = "corr.adjust-converted",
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
}

fn capture(
    source: &RequestSource<'_>,
    input: MatrixSource<'_>,
    sheet: &Path,
    schema: &MetadataConfig,
    db: &Database,
) -> Result<AdjustmentPlan> {
    source.with(db, |request| {
        let plan = preflight_adjustment_read_source_checked(
            input,
            sheet,
            request.correlation_design(),
            schema,
            &|| db.check_job(),
        )?;
        if plan.genes() < 2 {
            bail!("correlation requires at least two genes and two samples");
        }
        plan.verify_metadata_witness(&request.inputs)?;
        if !request.correlation_selects_genes() {
            let mut matrices = request.inputs.iter().filter(|input| input.kind == "MATRIX");
            let expected = matrices
                .next()
                .context("correlation request is missing its matrix witness")?;
            if matrices.next().is_some() {
                bail!("correlation request has ambiguous matrix witnesses");
            }
            plan.verify_matrix_witness(expected)?;
        }
        Ok(plan)
    })
}

/// One adjustment attempt's inputs, shared by every retry.
struct Attempt<'a, 'b> {
    resources: &'a ExecutionResources,
    matrix: &'a Path,
    sheet: &'a Path,
    source: &'a RequestSource<'b>,
    schema: &'a MetadataConfig,
    paths: &'a ProjectPaths,
    db: &'a Database,
}

fn attempt(job: &Attempt<'_, '_>, control: u64) -> Result<Outcome> {
    let Attempt {
        resources,
        matrix,
        sheet,
        source,
        schema,
        paths,
        db,
    } = *job;
    let check = || db.check_job();
    let Some(metadata) = db.representation_read_metadata_plan()? else {
        return Ok(Outcome::Original);
    };
    let mut request = metadata.request();
    request.memory_bytes = request
        .memory_bytes
        .checked_add(control)
        .context("converted discovery control memory overflow")?;
    request.disks.push(DiskRequest {
        path: paths.root.clone(),
        bytes: 64 * 1024,
    });
    let work = Arc::new(resources.reserve("adjust-converted-discover", request, &check)?);
    // Its bounded query cache fits in control through readmission. Every check
    // still reads current owner/cancellation/lease rows, without a read snapshot.
    let checks = db.with_job_check_session()?;
    let db = &checks;
    let check = || db.check_job();
    let reader = db
        .representation_read_session(metadata, work.clone(), &check)?
        .context("correlation project is busy; retry converted adjustment")?;
    let Some(choice) = reader.plan_selection_for_path(matrix, &check)? else {
        return Ok(Outcome::Original);
    };
    let choice_digest = rnaa_core::util::json_pretty_encoding_checked(&choice, &check)?.sha256;
    let mut request = projection::request(&choice)?;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(source.memory_bytes())
        .and_then(|n| n.checked_add(control))
        .context("converted inspection and frozen request memory overflow")?;
    let request = metadata.with_work(request)?;
    drop(choice);
    drop(reader);
    let work = readmit(unwrap(work)?, request, resources, paths, db, control)?;
    let reader = db
        .representation_read_session(metadata, work.clone(), &check)?
        .context("correlation project became busy after decoder admission")?;
    let choice = reader
        .plan_selection_for_path(matrix, &check)?
        .context("converted matrix disappeared during decoder admission")?;
    if rnaa_core::util::json_pretty_encoding_checked(&choice, &check)?.sha256 != choice_digest {
        bail!("converted matrix changed during decoder admission; retry");
    }
    let view = match reader.select_plan(&choice, &check)? {
        RepresentationReadOutcome::Ready(view) => view,
        RepresentationReadOutcome::Busy(key) => {
            drop(choice);
            drop(reader);
            return Ok(Outcome::Busy(key, unwrap(work)?));
        }
        RepresentationReadOutcome::Unavailable => {
            bail!("planned converted matrix became unavailable")
        }
    };
    let plan = capture(source, MatrixSource::Converted(&view), sheet, schema, db)?;
    let plan_digest = plan.fingerprint_checked(&check)?;
    let mut request = plan.execution_request(paths)?;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(source.memory_bytes())
        .and_then(|n| n.checked_add(control))
        .context("converted execution and frozen request memory overflow")?;
    let request = metadata.with_work(request)?;
    db.append_event("corr",None,"converted adjustment resources planned",serde_json::json!({"model":"converted-correlation-adjustment-v1","memory_bytes":request.memory_bytes,"output_bytes":plan.output_bytes(),"conversion":choice.provenance()}))?;
    drop(plan);
    drop(view);
    drop(choice);
    drop(reader);
    let work = readmit(unwrap(work)?, request, resources, paths, db, control)?;
    let reader = db
        .representation_read_session(metadata, work.clone(), &check)?
        .context("correlation project became busy after execution admission")?;
    let choice = reader
        .plan_selection_for_path(matrix, &check)?
        .context("converted matrix disappeared during execution admission")?;
    if rnaa_core::util::json_pretty_encoding_checked(&choice, &check)?.sha256 != choice_digest {
        bail!("converted matrix changed during execution admission; retry");
    }
    let view = match reader.select_plan(&choice, &check)? {
        RepresentationReadOutcome::Ready(view) => view,
        RepresentationReadOutcome::Busy(key) => {
            drop(choice);
            drop(reader);
            return Ok(Outcome::Busy(key, unwrap(work)?));
        }
        RepresentationReadOutcome::Unavailable => {
            bail!("planned converted matrix became unavailable")
        }
    };
    let plan = capture(source, MatrixSource::Converted(&view), sheet, schema, db)?;
    if plan.fingerprint_checked(&check)? != plan_digest {
        bail!("converted adjustment plan changed during capacity admission; retry");
    }
    db.append_event("corr",None,"converted adjustment resources admitted",serde_json::json!({"model":"converted-correlation-adjustment-v1","memory_bytes":work.snapshot().requested.memory_bytes,"conversion":choice.provenance()}))?;
    let mut adjusted = source.with(db, |request| {
        adjust_matrix_read_source_with_plan_checked(
            &plan,
            MatrixSource::Converted(&view),
            request.correlation_design(),
            schema,
            paths,
            &check,
        )
    })?;
    adjusted.genes = Vec::new();
    adjusted.samples = Vec::new();
    Ok(Outcome::Complete(adjusted))
}
