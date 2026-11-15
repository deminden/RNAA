use super::*;
mod catalog;
mod handoffs;
use crate::resources::{Admission, PoolLimits, ReservationOwner, ResourcePool};
#[cfg(unix)]
use std::os::unix::fs::OpenOptionsExt;
use std::{
    fs::{self, OpenOptions},
    io::Write,
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

fn claim(root: &Path, request: ResourceRequest) -> Result<ResourceReservation> {
    let pool = ResourcePool::open(&root.join("pool"))?;
    match pool.try_reserve(
        PoolLimits {
            cpu_threads: 8,
            memory_bytes: 2 * 1024 * 1024 * 1024,
            disk_headroom_bytes: 0,
        },
        ReservationOwner {
            project_root: root.canonicalize()?,
            attempt_id: uuid::Uuid::new_v4().to_string(),
            stage: "scratch_test".into(),
            run_accession: None,
        },
        request,
    )? {
        Admission::Granted(work) => Ok(work),
        Admission::Wait(wait) => bail!("unexpected test capacity wait: {wait:?}"),
    }
}
fn writer_work(root: &Path) -> Result<ResourceReservation> {
    claim(
        root,
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 128 * 1024 * 1024,
            disks: vec![DiskRequest {
                path: root.into(),
                bytes: 32 * 1024 * 1024,
            }],
        },
    )
}
fn file(scratch: &CodecScratch<'_>) -> Result<File> {
    let mut options = OpenOptions::new();
    options.read(true).write(true).create_new(true);
    #[cfg(unix)]
    options.mode(0o600);
    let file = options.open(scratch.path().join("values.h5"))?;
    scratch.created(&file)?;
    Ok(file)
}
fn options(apply: bool) -> ScratchCleanupOptions {
    ScratchCleanupOptions {
        apply,
        purge_expired: false,
        trash_days: 7,
        restore: None,
    }
}
fn cleanup(root: &Path, options: ScratchCleanupOptions) -> Result<serde_json::Value> {
    let inspection = claim(root, ScratchMaintenancePlan::inspection_request(root))?;
    let plan = ScratchMaintenancePlan::capture(root, root, &inspection, &|| Ok(()))?
        .context("unexpected busy scratch")?;
    drop(inspection);
    let work = claim(root, plan.request()?)?;
    Ok(serde_json::to_value(plan.execute(
        &work,
        options,
        &|| Ok(()),
    )?)?)
}
struct Worker(Option<Child>, PathBuf);
impl Drop for Worker {
    fn drop(&mut self) {
        if let Some(mut child) = self.0.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}
fn spawn(root: &Path, mode: &str) -> Result<Worker> {
    let path = root.join(format!("worker-{mode}.log"));
    let log = File::create(&path)?;
    let child = Command::new(std::env::current_exe()?)
        .args([
            "--exact",
            "codec_scratch::tests::scratch_crash_worker",
            "--nocapture",
        ])
        .env("RNAA_SCRATCH_TEST_ROOT", root)
        .env("RNAA_SCRATCH_TEST_MODE", mode)
        .stdout(Stdio::from(log.try_clone()?))
        .stderr(Stdio::from(log))
        .spawn()?;
    Ok(Worker(Some(child), path))
}
fn ready(worker: &mut Worker, root: &Path, marker: &str) -> Result<String> {
    let start = Instant::now();
    loop {
        if let Ok(value) = fs::read_to_string(root.join(marker)) {
            return Ok(value);
        }
        if let Some(status) = worker.0.as_mut().unwrap().try_wait()? {
            bail!(
                "scratch worker exited early: {status}\n{}",
                fs::read_to_string(&worker.1)?
            );
        }
        if start.elapsed() > Duration::from_secs(30) {
            bail!("scratch worker never reached {marker}");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
}
fn abandon(root: &Path, mode: &str) -> Result<String> {
    let mut child = spawn(root, mode)?;
    let id = ready(&mut child, root, "ready")?;
    drop(child);
    Ok(id)
}

#[test]
fn scratch_crash_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_SCRATCH_TEST_ROOT") else {
        return Ok(());
    };
    let root = PathBuf::from(root);
    let mode = std::env::var("RNAA_SCRATCH_TEST_MODE")?;
    let wait = |marker: &str, id: &str| -> Result<()> {
        // Publish the completed identity in one handoff. Creating the marker
        // before writing lets a concurrent parent observe an empty UUID.
        let mut ready = tempfile::NamedTempFile::new_in(&root)?;
        ready.write_all(id.as_bytes())?;
        ready.as_file().sync_all()?;
        ready.persist_noclobber(root.join(marker))?;
        loop {
            std::thread::sleep(Duration::from_millis(25));
        }
    };
    if mode == "writer" || mode == "unregistered" {
        let work = writer_work(&root)?;
        let scratch = CodecScratch::create(
            &ScratchDestination::capture(&root, &root)?,
            16 * 1024 * 1024,
            &work,
            &|| Ok(()),
        )?;
        let mut output = if mode == "unregistered" {
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(scratch.path().join("values.h5"))?
        } else {
            file(&scratch)?
        };
        output.write_all(b"real interrupted codec output")?;
        output.sync_all()?;
        return wait("ready", &scratch.operation_id());
    }
    let id = fs::read_to_string(root.join("ready"))?;
    let inspection = claim(&root, ScratchMaintenancePlan::inspection_request(&root))?;
    let plan = ScratchMaintenancePlan::capture(&root, &root, &inspection, &|| Ok(()))?.unwrap();
    drop(inspection);
    let work = claim(&root, plan.request()?)?;
    let mut options = options(true);
    if mode == "restore_after_move" {
        options.restore = Some(id.clone());
    }
    if mode == "purge_after_unlink" {
        options.purge_expired = true;
    }
    let _report = plan.execute(&work, options, &|| {
        let namespace = Namespace::load(&root)?.unwrap();
        let record = namespace.read(&id)?;
        let selected = match mode.as_str() {
            "trash_before_move" => {
                record.state == State::Trashing && namespace.live(&record).exists()
            }
            "trash_after_move" => {
                record.state == State::Trashing && namespace.location(&record, true).exists()
            }
            "restore_after_move" => {
                record.state == State::Restoring && namespace.live(&record).exists()
            }
            "purge_after_unlink" => {
                record.state == State::Purging
                    && namespace.location(&record, true).exists()
                    && !namespace.location(&record, true).join("values.h5").exists()
            }
            _ => false,
        };
        if selected {
            wait("ready-gc", &id)?;
        }
        Ok(())
    })?;
    bail!("collector did not reach controlled crash checkpoint")
}

#[test]
fn normal_drop_discards_only_owned_bytes_and_records_completion() -> Result<()> {
    let root = tempfile::tempdir()?;
    let work = writer_work(root.path())?;
    let scratch = CodecScratch::create(
        &ScratchDestination::capture(root.path(), root.path())?,
        16 * 1024 * 1024,
        &work,
        &|| Ok(()),
    )?;
    let id = scratch.operation_id();
    let path = scratch.path().to_path_buf();
    file(&scratch)?.write_all(b"owned")?;
    drop(scratch);
    assert!(!path.exists());
    let namespace = Namespace::load(root.path())?.unwrap();
    assert_eq!(namespace.read(&id)?.state, State::Discarded);
    assert!(
        cleanup(root.path(), options(false))?["complete"]
            .as_bool()
            .unwrap()
    );
    Ok(())
}

#[test]
fn live_writer_excludes_cleanup_then_killed_writer_can_trash_restore_and_expire() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut child = spawn(root.path(), "writer")?;
    let id = ready(&mut child, root.path(), "ready")?;
    let inspection = claim(
        root.path(),
        ScratchMaintenancePlan::inspection_request(root.path()),
    )?;
    assert!(
        ScratchMaintenancePlan::capture(root.path(), root.path(), &inspection, &|| Ok(()))?
            .is_none()
    );
    drop(inspection);
    drop(child);
    let namespace = Namespace::load(root.path())?.unwrap();
    let original = namespace.live(&namespace.read(&id)?);
    let bytes = fs::read(original.join("values.h5"))?;
    let preview = cleanup(root.path(), options(false))?;
    assert_eq!(preview["entries"][0]["action"], "trash");
    assert!(original.exists());
    let applied = cleanup(root.path(), options(true))?;
    assert_eq!(applied["entries"][0]["state"], "trashed");
    assert!(!original.exists());
    let mut restore = options(true);
    restore.restore = Some(id.clone());
    assert_eq!(
        cleanup(root.path(), restore)?["entries"][0]["action"],
        "restored"
    );
    assert_eq!(fs::read(original.join("values.h5"))?, bytes);
    let mut expire = options(true);
    expire.trash_days = 0;
    expire.purge_expired = true;
    assert_eq!(
        cleanup(root.path(), expire.clone())?["entries"][0]["state"],
        "trashed"
    );
    assert_eq!(
        cleanup(root.path(), expire)?["entries"][0]["state"],
        "purged"
    );
    Ok(())
}

#[test]
fn unregistered_extra_hardlinked_and_substituted_files_are_preserved() -> Result<()> {
    for mode in ["unregistered", "extra", "hardlink", "substitute"] {
        let root = tempfile::tempdir()?;
        let id = abandon(
            root.path(),
            if mode == "unregistered" {
                "unregistered"
            } else {
                "writer"
            },
        )?;
        let namespace = Namespace::load(root.path())?.unwrap();
        let path = namespace.live(&namespace.read(&id)?);
        match mode {
            "extra" => fs::write(path.join("foreign"), b"preserve")?,
            "hardlink" => fs::hard_link(path.join("values.h5"), root.path().join("foreign-link"))?,
            "substitute" => {
                fs::rename(&path, root.path().join("saved"))?;
                fs::create_dir(&path)?;
                fs::write(path.join("values.h5"), b"foreign")?;
            }
            _ => {}
        }
        let before = fs::read(path.join("values.h5"))?;
        let report = cleanup(root.path(), options(true))?;
        assert_eq!(report["complete"], false, "{mode}: {report}");
        assert_eq!(report["entries"][0]["action"], "held");
        assert_eq!(fs::read(path.join("values.h5"))?, before);
    }
    Ok(())
}

#[test]
fn changed_journal_and_capacity_refusal_cannot_move_diagnostic_bytes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let id = abandon(root.path(), "writer")?;
    let inspection = claim(
        root.path(),
        ScratchMaintenancePlan::inspection_request(root.path()),
    )?;
    let plan = ScratchMaintenancePlan::capture(root.path(), root.path(), &inspection, &|| Ok(()))?
        .unwrap();
    drop(inspection);
    let mut short = plan.request()?;
    short.memory_bytes -= 1;
    let work = claim(root.path(), short)?;
    assert!(plan.execute(&work, options(true), &|| Ok(())).is_err());
    drop(work);
    let mut short = plan.request()?;
    short.disks[0].bytes -= 1;
    let work = claim(root.path(), short)?;
    assert!(plan.execute(&work, options(true), &|| Ok(())).is_err());
    drop(work);
    let namespace = Namespace::load(root.path())?.unwrap();
    let live = namespace.live(&namespace.read(&id)?);
    let bytes = fs::read(live.join("values.h5"))?;
    let work = claim(root.path(), plan.request()?)?;
    fs::write(
        namespace.root.join("records").join(format!("{id}.json")),
        b"tampered",
    )?;
    assert!(plan.execute(&work, options(true), &|| Ok(())).is_err());
    assert_eq!(fs::read(live.join("values.h5"))?, bytes);
    Ok(())
}

#[test]
fn changed_destination_and_unknown_namespace_entries_cannot_be_adopted() -> Result<()> {
    let root = tempfile::tempdir()?;
    let staging = root.path().join("staging");
    fs::create_dir(&staging)?;
    let destination = ScratchDestination::capture(root.path(), &staging)?;
    let work = writer_work(root.path())?;
    fs::rename(&staging, root.path().join("saved-staging"))?;
    fs::create_dir(&staging)?;
    assert!(CodecScratch::create(&destination, 16 * 1024 * 1024, &work, &|| Ok(())).is_err());
    assert_eq!(fs::read_dir(&staging)?.count(), 0);
    drop(work);
    let id = abandon(root.path(), "writer")?;
    let namespace = Namespace::load(root.path())?.unwrap();
    fs::write(
        namespace.root.join("foreign-support"),
        b"unregistered bytes",
    )?;
    let unknown = namespace
        .root
        .join("live")
        .join(uuid::Uuid::new_v4().to_string());
    fs::create_dir(&unknown)?;
    fs::write(unknown.join("foreign"), b"not our output")?;
    let report = cleanup(root.path(), options(true))?;
    assert_eq!(report["complete"], false);
    assert!(
        report["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["operation_id"] == id && e["state"] == "trashed")
    );
    assert_eq!(
        fs::read(namespace.root.join("foreign-support"))?,
        b"unregistered bytes"
    );
    assert_eq!(fs::read(unknown.join("foreign"))?, b"not our output");
    Ok(())
}

#[test]
fn changed_trashed_bytes_or_permissions_block_restore_and_purge() -> Result<()> {
    for permissions in [false, true] {
        let root = tempfile::tempdir()?;
        let id = abandon(root.path(), "writer")?;
        let mut config = options(true);
        config.trash_days = 0;
        cleanup(root.path(), config.clone())?;
        let namespace = Namespace::load(root.path())?.unwrap();
        let path = namespace
            .location(&namespace.read(&id)?, true)
            .join("values.h5");
        if permissions {
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                fs::set_permissions(&path, fs::Permissions::from_mode(0o644))?;
            }
        } else {
            fs::write(&path, b"changed diagnostic bytes")?;
        }
        let bytes = fs::read(&path)?;
        config.purge_expired = true;
        assert_eq!(cleanup(root.path(), config)?["complete"], false);
        assert_eq!(fs::read(&path)?, bytes);
        let mut restore = options(true);
        restore.restore = Some(id);
        assert_eq!(cleanup(root.path(), restore)?["complete"], false);
        assert_eq!(fs::read(&path)?, bytes);
    }
    Ok(())
}

#[test]
fn killed_collectors_resume_trash_restore_and_partial_purge_from_durable_intents() -> Result<()> {
    for mode in [
        "trash_before_move",
        "trash_after_move",
        "restore_after_move",
        "purge_after_unlink",
    ] {
        let root = tempfile::tempdir()?;
        let id = abandon(root.path(), "writer")?;
        if mode.starts_with("restore") || mode.starts_with("purge") {
            let mut config = options(true);
            config.trash_days = 0;
            cleanup(root.path(), config)?;
        }
        let mut child = spawn(root.path(), mode)?;
        assert_eq!(ready(&mut child, root.path(), "ready-gc")?, id);
        drop(child);
        let mut config = options(true);
        config.purge_expired = mode.starts_with("purge");
        // Restored diagnostics remain abandoned, and may be explicitly trashed
        // again by this applied GC. They never become a scientific result.
        if mode == "restore_after_move" {
            let mut restore = options(true);
            restore.restore = Some(id.clone());
            assert_eq!(
                cleanup(root.path(), restore)?["entries"][0]["state"],
                "abandoned"
            );
        }
        let report = cleanup(root.path(), config)?;
        assert_eq!(report["complete"], true, "{mode}: {report}");
        let namespace = Namespace::load(root.path())?.unwrap();
        let record = namespace.read(&id)?;
        if mode.starts_with("purge") {
            assert_eq!(record.state, State::Purged);
        } else {
            assert_eq!(record.state, State::Trashed);
            assert_eq!(
                fs::read(namespace.location(&record, true).join("values.h5"))?,
                b"real interrupted codec output"
            );
        }
    }
    Ok(())
}
