//! Observe the actual post-inspection readmission. A live decoded report or
//! CPU claim must not remain while another process owns the required memory.
use super::*;
use rnaa_core::{
    ManifestArtifact,
    codec_scratch::{CodecScratch, NAMESPACE, ScratchDestination, ScratchMaintenancePlan},
    resources::{ExecutionResources, ReservationOwner, ResourceRequest},
};
use std::{
    io::Write,
    process::Stdio,
    time::{Duration, Instant},
};

struct Worker(std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn scratch_wait_writer_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_SCRATCH_WAIT_ROOT") else {
        return Ok(());
    };
    let root = std::path::PathBuf::from(root);
    let path = std::env::var_os("RNAA_SCRATCH_WAIT_SOURCE").context("test source missing")?;
    let input = ManifestArtifact::snapshot("COUNTS", Path::new(&path))?;
    let resources = producer::resources(&root)?;
    use rnaa_stages::format_conversion::{ConversionIo, TextInspection, TextLayout};
    let io = ConversionIo::capture(&root, &root)?;
    let work = resources.reserve(
        "inspection",
        TextInspection::request_with_io(&input, &io)?,
        &|| Ok(()),
    )?;
    let inspection =
        TextInspection::capture_with_io(&input, TextLayout::Plain, &work, &io, &|| Ok(()))?;
    drop(work);
    let work = resources.reserve("planning", inspection.planning_request()?, &|| Ok(()))?;
    let plan = inspection.plan(&work, &root, &|| Ok(()))?;
    drop(work);
    let work = resources.reserve("conversion", plan.request_with_io(&io)?, &|| Ok(()))?;
    let conversion = plan.convert_with_io(&work, &io, &|| Ok(()))?;
    let path = Path::new(&conversion.receipt().derived.path);
    assert!(fs::metadata(path)?.len() > 0);
    // The observer must never see an empty/partial operation ID and kill the
    // writer before its readiness signal is complete.
    let ready = root.join("scratch-ready.pending");
    fs::write(
        &ready,
        path.parent()
            .unwrap()
            .file_name()
            .unwrap()
            .as_encoded_bytes(),
    )?;
    fs::rename(ready, root.join("scratch-ready"))?;
    loop {
        std::thread::sleep(Duration::from_millis(25));
    }
}

#[cfg(unix)]
#[test]
fn complete_scratch_readmission_retains_only_control_and_fences_cancel_or_catalog_change()
-> Result<()> {
    for outcome in ["release", "cancel", "catalog"] {
        let f = fixture(false)?;
        let original = f.head.payload_path.join("de/gene_counts.tsv");
        let scientific = fs::read(&original)?;
        let mut writer = Worker(
            Command::new(std::env::current_exe()?)
                .args([
                    "--exact",
                    "format_migration::scratch_wait::scratch_wait_writer_worker",
                    "--nocapture",
                ])
                .env("RNAA_SCRATCH_WAIT_ROOT", f.root.path())
                .env("RNAA_SCRATCH_WAIT_SOURCE", &original)
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()?,
        );
        let started = Instant::now();
        let id = loop {
            if let Ok(id) = fs::read_to_string(f.root.path().join("scratch-ready")) {
                uuid::Uuid::parse_str(&id)
                    .context("scratch readiness has an incomplete operation ID")?;
                break id;
            }
            assert!(
                writer.0.try_wait()?.is_none(),
                "writer exited before a real HDF5 result"
            );
            assert!(started.elapsed() < Duration::from_secs(20));
            std::thread::sleep(Duration::from_millis(10));
        };
        writer.0.kill()?;
        writer.0.wait()?;
        let live = f
            .root
            .path()
            .join(NAMESPACE)
            .join("live")
            .join(&id)
            .join("values.h5");
        let bytes = fs::read(&live).with_context(|| {
            format!(
                "missing killed writer output: outcome={outcome}, id={id:?}, path={}",
                live.display()
            )
        })?;
        let resources = producer::resources(f.root.path())?;
        let destination = ScratchDestination::capture(f.root.path(), f.root.path())?;
        let work = resources.reserve("fixture", destination.request(1024)?, &|| Ok(()))?;
        for _ in 0..64 {
            let scratch = CodecScratch::create(&destination, 1024, &work, &|| Ok(()))?;
            let mut options = fs::OpenOptions::new();
            options.write(true).create_new(true);
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
            let mut file = options.open(scratch.path().join("values.h5"))?;
            scratch.created(&file)?;
            file.write_all(b"completed fixture")?;
        }
        drop(work);
        let config_path = ProjectPaths::new(f.root.path()).config_path;
        let mut config = ProjectConfig::load(&config_path)?;
        config.resources.memory_mb = 128;
        config.resources.wait_seconds = 10;
        config.save(&config_path)?;
        let observer = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: f.root.path().canonicalize()?,
                attempt_id: "hold-scratch-memory".into(),
                stage: "observer".into(),
                run_accession: None,
            },
        )?;
        let work = observer.reserve(
            "measure",
            ScratchMaintenancePlan::inspection_request(f.root.path()),
            &|| Ok(()),
        )?;
        let plan =
            ScratchMaintenancePlan::capture(f.root.path(), f.root.path(), &work, &|| Ok(()))?
                .unwrap();
        drop(work);
        assert!(
            plan.request()?.memory_bytes > 65 * 1024 * 1024,
            "fixture must require readmission beyond the inspection window"
        );
        let held = observer.reserve(
            "memory",
            ResourceRequest {
                cpu_threads: 0,
                memory_bytes: 63 * 1024 * 1024,
                disks: vec![],
            },
            &|| Ok(()),
        )?;
        let stdout = f.root.path().join("scratch-output");
        let stderr = f.root.path().join("scratch-errors");
        let mut child = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(f.root.path())
                .args(["storage", "scratch", "gc", "--apply"])
                .stdout(fs::File::create(&stdout)?)
                .stderr(fs::File::create(&stderr)?)
                .spawn()?,
        );
        let started = Instant::now();
        loop {
            let state = observer.pool().snapshot()?;
            if fs::read_to_string(&stderr)?.contains("waiting for scratch cleanup capacity")
                && let Some(waiter) = state
                    .reservations
                    .iter()
                    .find(|r| r.owner.stage.starts_with("scratch_cleanup."))
            {
                assert_eq!(waiter.requested.cpu_threads, 0);
                assert!(waiter.requested.memory_bytes < 4 * 1024 * 1024);
                assert!(
                    waiter
                        .requested
                        .disks
                        .iter()
                        .all(|d| d.bytes <= rnaa_core::codec_scratch::JOURNAL_BYTES)
                );
                break;
            }
            assert!(
                child.0.try_wait()?.is_none(),
                "cleanup exited before actual complete-capacity wait: {outcome}\n{}",
                fs::read_to_string(&stderr)?
            );
            assert!(started.elapsed() < Duration::from_secs(20));
            std::thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(
            fs::read(&live).with_context(|| format!(
                "live scratch changed during complete-capacity wait: {outcome}"
            ))?,
            bytes
        );
        if outcome == "cancel" {
            assert_eq!(
                unsafe { libc::kill(child.0.id() as libc::pid_t, libc::SIGTERM) },
                0
            );
            assert!(!child.0.wait()?.success());
            drop(held);
        } else {
            if outcome == "catalog" {
                fs::write(
                    f.root.path().join(NAMESPACE).join("records/foreign"),
                    b"preserve unindexed metadata",
                )?;
            }
            drop(held);
            assert_eq!(child.0.wait()?.success(), outcome == "release");
        }
        let output: Value = serde_json::from_slice(&fs::read(stdout)?)?;
        assert_eq!(output["complete"], outcome == "release");
        if outcome == "release" {
            assert!(!live.exists());
            assert!(
                output["entries"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|e| e["operation_id"] == id && e["state"] == "trashed")
            );
        } else {
            assert_eq!(
                fs::read(&live)
                    .with_context(|| format!("scratch was not preserved after {outcome}: {id}"))?,
                bytes
            );
        }
        assert_eq!(fs::read(&original)?, scientific);
        assert!(f.db.verify_generation_head(&f.head)?);
        assert_eq!(observer.pool().snapshot()?.memory_bytes, 0);
    }
    Ok(())
}
