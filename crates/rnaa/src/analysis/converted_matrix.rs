//! Rebuild converted-input plans after admission; no decoded proof crosses waits.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectPaths,
    generations::representations::{
        RepresentationMetadataPlan, RepresentationReadOutcome, RepresentationReadWait,
    },
    resources::{Admission, DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    util::{json_pretty_encoding_checked, json_size_checked},
};
use rnaa_stages::{format_conversion::projection, matrix_source::MatrixSource};
use serde::Serialize;
use std::{
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
#[cfg(test)]
mod tests;

/// Plans are bounded DTOs, not capabilities. Every callback receives a freshly
/// borrowed view and may not return a reader or another live input capability.
pub(super) trait Operation {
    type Inspection: Serialize;
    type Plan: Serialize;
    type Output;
    fn label(&self) -> &'static str;
    fn control_bytes(&self) -> Result<u64>;
    fn inspect(&self, source: MatrixSource<'_>) -> Result<Self::Inspection>;
    /// None is appropriate only when plan() does no additional input decoding.
    /// Requests here and execution_request include complete decoder work.
    fn planning_request(
        &self,
        input: &Self::Inspection,
        source: MatrixSource<'_>,
    ) -> Result<Option<ResourceRequest>>;
    fn plan(&self, input: Self::Inspection, source: MatrixSource<'_>) -> Result<Self::Plan>;
    fn execution_request(
        &self,
        plan: &Self::Plan,
        source: MatrixSource<'_>,
    ) -> Result<ResourceRequest>;
    fn execute(&self, plan: &Self::Plan, source: MatrixSource<'_>) -> Result<Self::Output>;
    /// Own returned models/tables through their lifetime; decoder/proof claims
    /// have ended. Persistent files already occupy real filesystem space.
    fn retained_request(&self, plan: &Self::Plan, output: &Self::Output)
    -> Result<ResourceRequest>;
}

pub(super) struct Retained<T> {
    pub value: T,
    pub work: ResourceReservation,
}

pub(super) fn control_bytes(value: &impl Serialize, db: &Database) -> Result<u64> {
    json_size_checked(value, &|| db.check_job())?
        .checked_mul(128)
        .and_then(|n| n.checked_add(1024 * 1024))
        .context("converted input retained control memory overflow")
}

pub(super) fn fingerprint(value: &impl Serialize, db: &Database) -> Result<String> {
    Ok(json_pretty_encoding_checked(value, &|| db.check_job())?.sha256)
}

/// Keep only a bounded digest across retries. A lost or replaced mandatory
/// conversion cannot turn a previously converted operation into original work.
#[derive(Default)]
pub(super) struct SelectionGuard(Option<String>);
impl SelectionGuard {
    pub(super) fn observe(&mut self, digest: Option<&str>) -> Result<()> {
        match (self.0.as_deref(), digest) {
            (Some(expected), Some(actual)) if expected == actual => Ok(()),
            (None, Some(actual)) => {
                self.0 = Some(actual.to_owned());
                Ok(())
            }
            (None, None) => Ok(()),
            _ => bail!("scientific input selection changed across admission/blob retries; retry"),
        }
    }
}

/// No decoded input plan or read pin belongs in retry state. Its reservation
/// owns only the bounded control frame until the next catalog readmission.
pub(super) struct RetryState {
    pub budget: WaitBudget,
    pub selection: SelectionGuard,
    pub work: Option<ResourceReservation>,
}
impl RetryState {
    pub fn new(timeout: Duration) -> Self {
        Self {
            budget: WaitBudget::new(timeout),
            selection: SelectionGuard::default(),
            work: None,
        }
    }
}

/// Charge actual waiting across all readmissions/blob retries against one
/// budget. Native computation time does not consume the wait allowance.
pub(super) struct WaitBudget {
    spent: Duration,
    maximum: Duration,
}
impl WaitBudget {
    pub(super) fn new(maximum: Duration) -> Self {
        Self {
            spent: Duration::ZERO,
            maximum,
        }
    }
    pub(super) fn check(&self, started: Instant) -> Result<()> {
        if self.spent.saturating_add(started.elapsed()) >= self.maximum {
            bail!("converted input admission timed out across capacity/blob waits; retry");
        }
        Ok(())
    }
    pub(super) fn finish(&mut self, started: Option<Instant>) -> Result<()> {
        if let Some(started) = started {
            self.check(started)?;
            self.spent = self.spent.saturating_add(started.elapsed());
        }
        Ok(())
    }
}

pub(super) fn claim(
    resources: &ExecutionResources,
    label: &str,
    request: ResourceRequest,
    db: &Database,
    budget: &mut WaitBudget,
) -> Result<ResourceReservation> {
    let mut waiting = None;
    loop {
        db.check_job()?;
        if let Some(started) = waiting {
            budget.check(started)?;
        }
        let result = resources.try_reserve(label, request.clone())?;
        db.check_job()?;
        match result {
            Admission::Granted(work) => {
                budget.finish(waiting)?;
                return Ok(work);
            }
            Admission::Wait(_) => {
                let started = *waiting.get_or_insert_with(Instant::now);
                budget.check(started)?;
                std::thread::sleep(Duration::from_millis(50));
            }
        }
    }
}

pub(super) fn with_control(
    mut request: ResourceRequest,
    control: u64,
    paths: &ProjectPaths,
) -> Result<ResourceRequest> {
    request.memory_bytes = request
        .memory_bytes
        .checked_add(control)
        .context("converted input and control memory overflow")?;
    request.disks.push(DiskRequest {
        path: paths.root.clone(),
        bytes: 64 * 1024,
    });
    Ok(request)
}

pub(super) fn unwrap(work: Arc<ResourceReservation>) -> Result<ResourceReservation> {
    Arc::try_unwrap(work).map_err(|_| {
        anyhow::anyhow!("converted input kept decoded proof or reader exclusion before waiting")
    })
}

pub(super) fn readmit(
    mut work: ResourceReservation,
    request: ResourceRequest,
    control: u64,
    paths: &ProjectPaths,
    db: &Database,
    budget: &mut WaitBudget,
) -> Result<Arc<ResourceReservation>> {
    let frame = json_size_checked(&request, &|| db.check_job())?
        .checked_mul(32)
        .and_then(|n| n.checked_add(control))
        .and_then(|n| n.checked_add(64 * 1024))
        .context("converted admission frame memory overflow")?;
    if frame > work.snapshot().requested.memory_bytes {
        bail!("converted admission frame exceeds its existing allowance");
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
        bail!("converted input could not release full work before waiting");
    }
    let mut waiting = None;
    loop {
        db.check_job()?;
        if let Some(started) = waiting {
            budget.check(started)?;
        }
        let result = work.try_resize(request.clone())?;
        db.check_job()?;
        if result.is_none() {
            budget.finish(waiting)?;
            return Ok(Arc::new(work));
        }
        let started = *waiting.get_or_insert_with(Instant::now);
        budget.check(started)?;
        std::thread::sleep(Duration::from_millis(50));
    }
}

enum Selected<T> {
    Ready(T),
    Busy(RepresentationReadWait),
}
fn selected<T>(
    db: &Database,
    metadata: RepresentationMetadataPlan,
    work: &Arc<ResourceReservation>,
    matrix: &Path,
    digest: &str,
    run: impl FnOnce(MatrixSource<'_>) -> Result<T>,
) -> Result<Selected<T>> {
    // Reuse the bounded connection, not an ownership decision or read snapshot.
    // This phase-local session drops with its reader before any readmission.
    let checks = db.with_job_check_session()?;
    let check = || checks.check_job();
    let reader = db
        .representation_read_session(metadata, work.clone(), &check)?
        .context("converted matrix project is busy after admission; retry")?;
    let choice = reader
        .plan_selection_for_path(matrix, &check)?
        .context("converted matrix disappeared during admission; retry")?;
    if fingerprint(&choice, db)? != digest {
        bail!("converted matrix changed during admission; retry");
    }
    match reader.select_plan(&choice, &check)? {
        RepresentationReadOutcome::Ready(view) => {
            let value = run(MatrixSource::Converted(&view))?;
            view.verify(&check)?;
            Ok(Selected::Ready(value))
        }
        RepresentationReadOutcome::Busy(key) => Ok(Selected::Busy(key)),
        RepresentationReadOutcome::Unavailable => {
            bail!("planned converted matrix became unavailable")
        }
    }
}

enum Attempt<T> {
    Original,
    Complete(Retained<T>),
    Busy(RepresentationReadWait, ResourceReservation),
}

fn attempt<O: Operation>(
    operation: &O,
    matrix: &Path,
    resources: &ExecutionResources,
    paths: &ProjectPaths,
    db: &Database,
    control: u64,
    retry: &mut RetryState,
) -> Result<Attempt<O::Output>> {
    let previous = retry.work.take();
    let budget = &mut retry.budget;
    let selection = &mut retry.selection;
    let check = || db.check_job();
    let Some(metadata) = db.representation_read_metadata_plan()? else {
        selection.observe(None)?;
        return Ok(Attempt::Original);
    };
    let request = with_control(metadata.request(), control, paths)?;
    let work = if let Some(work) = previous {
        readmit(work, request, control, paths, db, budget)?
    } else {
        Arc::new(claim(resources, operation.label(), request, db, budget)?)
    };
    let reader = db
        .representation_read_session(metadata, work.clone(), &check)?
        .context("converted matrix project is busy; retry")?;
    let Some(choice) = reader.plan_selection_for_path(matrix, &check)? else {
        selection.observe(None)?;
        return Ok(Attempt::Original);
    };
    let choice_digest = fingerprint(&choice, db)?;
    selection.observe(Some(&choice_digest))?;
    let inspection_request = with_control(
        metadata.with_work(projection::request(&choice)?)?,
        control,
        paths,
    )?;
    drop(choice);
    drop(reader);
    let work = readmit(
        unwrap(work)?,
        inspection_request,
        control,
        paths,
        db,
        budget,
    )?;
    let first = selected(db, metadata, &work, matrix, &choice_digest, |source| {
        let input = operation.inspect(source)?;
        let digest = fingerprint(&input, db)?;
        if let Some(request) = operation.planning_request(&input, source)? {
            Ok((
                digest,
                Some(with_control(metadata.with_work(request)?, control, paths)?),
                None,
            ))
        } else {
            let plan = operation.plan(input, source)?;
            Ok((digest, None, Some(plan)))
        }
    })?;
    let Selected::Ready((inspection_digest, planning_request, plan)) = first else {
        let Selected::Busy(key) = first else {
            unreachable!()
        };
        return Ok(Attempt::Busy(key, unwrap(work)?));
    };
    let (work, plan) = if let Some(request) = planning_request {
        let work = readmit(unwrap(work)?, request, control, paths, db, budget)?;
        let selected = selected(db, metadata, &work, matrix, &choice_digest, |source| {
            let input = operation.inspect(source)?;
            if fingerprint(&input, db)? != inspection_digest {
                bail!("converted input changed before model planning; retry");
            }
            let request = operation
                .planning_request(&input, source)?
                .context("converted planning phase changed")?;
            source.validate_work(request)?;
            operation.plan(input, source)
        })?;
        let Selected::Ready(plan) = selected else {
            let Selected::Busy(key) = selected else {
                unreachable!()
            };
            return Ok(Attempt::Busy(key, unwrap(work)?));
        };
        (work, plan)
    } else {
        (work, plan.context("converted input plan missing")?)
    };
    let plan_digest = fingerprint(&plan, db)?;
    // Request construction only borrows fresh authority, never a decoded model.
    let request = selected(db, metadata, &work, matrix, &choice_digest, |source| {
        operation.execution_request(&plan, source)
    })?;
    let Selected::Ready(request) = request else {
        let Selected::Busy(key) = request else {
            unreachable!()
        };
        drop(plan);
        return Ok(Attempt::Busy(key, unwrap(work)?));
    };
    let request = with_control(metadata.with_work(request)?, control, paths)?;
    db.append_event(
        "corr",
        None,
        "converted input resources planned",
        serde_json::json!({"phase":operation.label(),"memory_bytes":request.memory_bytes}),
    )?;
    drop(plan);
    let work = readmit(unwrap(work)?, request, control, paths, db, budget)?;
    let output = selected(db, metadata, &work, matrix, &choice_digest, |source| {
        let input = operation.inspect(source)?;
        if fingerprint(&input, db)? != inspection_digest {
            bail!("converted input changed before execution; retry");
        }
        if let Some(request) = operation.planning_request(&input, source)? {
            source.validate_work(request)?;
        }
        let plan = operation.plan(input, source)?;
        if fingerprint(&plan, db)? != plan_digest {
            bail!("converted model/shape/resource plan changed before execution; retry");
        }
        source.validate_work(operation.execution_request(&plan, source)?)?;
        db.append_event("corr", None, "converted input resources admitted", serde_json::json!({"phase":operation.label(),"memory_bytes":work.snapshot().requested.memory_bytes,"conversion":source.representation().context("converted plan missing")?.provenance()}))?;
        let value = operation.execute(&plan, source)?;
        let retained = with_control(operation.retained_request(&plan, &value)?, control, paths)?;
        Ok((value, retained))
    })?;
    let Selected::Ready((value, retained)) = output else {
        let Selected::Busy(key) = output else {
            unreachable!()
        };
        return Ok(Attempt::Busy(key, unwrap(work)?));
    };
    // Field order also protects failures while shrinking the live claim: owned
    // models/tables drop before their reservation, never after it.
    let mut output = Retained {
        value,
        work: unwrap(work)?,
    };
    if output.work.try_resize(retained)?.is_some() {
        bail!("converted output could not retain its complete lifetime allowance");
    }
    Ok(Attempt::Complete(output))
}

pub(super) fn run<O: Operation>(
    operation: &O,
    matrix: &Path,
    resources: &ExecutionResources,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<Option<Retained<O::Output>>> {
    let control = operation.control_bytes()?;
    let mut retry = RetryState::new(resources.timeout());
    loop {
        match attempt(operation, matrix, resources, paths, db, control, &mut retry)? {
            Attempt::Original => return Ok(None),
            Attempt::Complete(output) => return Ok(Some(output)),
            Attempt::Busy(key, mut work) => {
                let request = with_control(key.request(), control, paths)?;
                if work.try_resize(request)?.is_some() {
                    bail!("converted blob wait retained full work");
                }
                db.append_event("corr", None, "converted input blob wait", serde_json::json!({"phase":operation.label(),"memory_bytes":work.snapshot().requested.memory_bytes}))?;
                let mut waiting = None;
                loop {
                    db.check_job()?;
                    if let Some(started) = waiting {
                        retry.budget.check(started)?;
                    }
                    if key.available(&|| db.check_job())? {
                        retry.budget.finish(waiting)?;
                        break;
                    }
                    let started = *waiting.get_or_insert_with(Instant::now);
                    retry.budget.check(started)?;
                    std::thread::sleep(Duration::from_millis(25));
                }
                // Retain the bounded frame through catalog readmission too.
                retry.work = Some(work);
            }
        }
    }
}
