//! Separate diagnostic scratch maintenance; no scientific catalog writer opens.
use super::maintenance_signals::Signals;
use crate::cli::ScratchStorageCommand;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database,
    codec_scratch::{ScratchCleanupOptions, ScratchMaintenancePlan},
    resources::{Admission, DiskRequest, ExecutionResources, ReservationOwner, ResourceRequest},
};
use std::{
    path::Path,
    time::{Duration, Instant},
};

fn wait<T>(
    timeout: Duration,
    spent: &mut Duration,
    check: &impl Fn() -> Result<()>,
    mut attempt: impl FnMut() -> Result<Option<T>>,
) -> Result<T> {
    let mut started = None;
    loop {
        check()?;
        if started.is_some_and(|start: Instant| spent.saturating_add(start.elapsed()) >= timeout) {
            bail!("scratch cleanup capacity wait timed out; retry");
        }
        if let Some(value) = attempt()? {
            check()?;
            if let Some(start) = started {
                *spent = spent.saturating_add(start.elapsed());
                if *spent >= timeout {
                    bail!("scratch cleanup capacity wait timed out; retry");
                }
            }
            return Ok(value);
        }
        if started.is_none() {
            eprintln!("waiting for scratch cleanup capacity");
        }
        started.get_or_insert_with(Instant::now);
        std::thread::sleep(Duration::from_millis(25));
    }
}
pub(super) fn run(project: &Path, command: ScratchStorageCommand) -> Result<()> {
    let signals = Signals::install()?;
    let check = || signals.check();
    let options = match command {
        ScratchStorageCommand::Status => ScratchCleanupOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
            restore: None,
        },
        ScratchStorageCommand::Gc {
            apply,
            purge_expired,
            trash_days,
        } => ScratchCleanupOptions {
            apply,
            purge_expired,
            trash_days,
            restore: None,
        },
        ScratchStorageCommand::Restore { operation } => {
            uuid::Uuid::parse_str(&operation)?;
            ScratchCleanupOptions {
                apply: true,
                purge_expired: false,
                trash_days: 7,
                restore: Some(operation),
            }
        }
    };
    let mut emitted = false;
    let result = (|| -> Result<()> {
        check()?;
        let db = Database::open_representation_inspection(project)?;
        let root = db
            .path()
            .parent()
            .context("scratch project root missing")?
            .canonicalize()?;
        let policy = db.maintenance_config(&check)?.resources;
        let control = (root.as_os_str().len() as u64)
            .checked_add(policy.pool_root.len() as u64)
            .and_then(|n| n.checked_mul(128))
            .and_then(|n| n.checked_add(256 * 1024))
            .context("scratch control frame overflow")?;
        let resources = ExecutionResources::open(
            &policy,
            ReservationOwner {
                project_root: root.clone(),
                attempt_id: uuid::Uuid::new_v4().to_string(),
                stage: "scratch_cleanup".into(),
                run_accession: None,
            },
        )?;
        let complete = |mut request: ResourceRequest| -> Result<ResourceRequest> {
            request.memory_bytes = request
                .memory_bytes
                .checked_add(control)
                .context("scratch complete memory overflow")?;
            Ok(request)
        };
        let mut spent = Duration::ZERO;
        let mut work = wait(resources.timeout(), &mut spent, &check, || match resources
            .try_reserve(
                "inspection",
                complete(ScratchMaintenancePlan::inspection_request(&root))?,
            )? {
            Admission::Granted(work) => Ok(Some(work)),
            Admission::Wait(_) => Ok(None),
        })?;
        let Some(plan) = ScratchMaintenancePlan::capture(&root, &root, &work, &check)? else {
            println!(
                "{}",
                serde_json::json!({"schema_version":1,"applied":options.apply,"busy":true,"complete":false,"entries":[]})
            );
            emitted = true;
            bail!("codec scratch has live writers; retry after they finish");
        };
        let request = complete(plan.request()?)?;
        if work
            .try_resize(ResourceRequest {
                cpu_threads: 0,
                memory_bytes: control,
                disks: vec![DiskRequest {
                    path: root.clone(),
                    bytes: rnaa_core::codec_scratch::JOURNAL_BYTES,
                }],
            })?
            .is_some()
        {
            bail!("scratch cleanup could not retain its control frame");
        }
        wait(resources.timeout(), &mut spent, &check, || {
            Ok(work.try_resize(request.clone())?.is_none().then_some(()))
        })?;
        let report = plan.execute(&work, options.clone(), &check)?;
        check()?;
        println!("{}", serde_json::to_string_pretty(&report)?);
        emitted = true;
        if report.busy {
            bail!("codec scratch has live writers; retry after they finish");
        }
        if !report.complete {
            bail!("scratch cleanup preserved unverified paths; inspect the JSON reasons");
        }
        Ok(())
    })();
    if let Err(error) = &result
        && !emitted
    {
        println!(
            "{}",
            serde_json::json!({"schema_version":1,"applied":options.apply,"busy":false,"complete":false,"error":format!("{error:#}")})
        );
    }
    result
}
