//! Whole-command recovery of actual codec output over explicitly controlled
//! sealed producer fixtures. This is not historical executable qualification.
use super::*;
use anyhow::{bail, ensure};
use rnaa_core::codec_scratch::NAMESPACE;
use std::{
    process::{Child, Stdio},
    time::{Duration, Instant},
};
fn scratch(root: &Path, args: &[&str]) -> Result<Output> {
    Ok(Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .args(["storage", "scratch"])
        .args(args)
        .output()?)
}
fn scratch_report(root: &Path, args: &[&str]) -> Result<Value> {
    let out = scratch(root, args)?;
    ensure!(
        out.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(serde_json::from_slice(&out.stdout)?)
}
fn original_payloads(
    head: &GenerationHead,
) -> Result<std::collections::BTreeMap<std::path::PathBuf, String>> {
    let mut pending = vec![head.payload_path.clone()];
    let mut result = std::collections::BTreeMap::new();
    while let Some(path) = pending.pop() {
        let metadata = path.symlink_metadata()?;
        ensure!(!metadata.file_type().is_symlink());
        if metadata.is_dir() {
            for entry in fs::read_dir(path)? {
                pending.push(entry?.path());
            }
        } else {
            ensure!(metadata.is_file());
            result.insert(path.clone(), rnaa_core::util::compute_sha256(&path)?);
        }
    }
    Ok(result)
}
struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn scratch_preview_keeps_legacy_catalog_read_only_and_completed_conversion_has_no_live_scratch()
-> Result<()> {
    let f = fixture(true)?;
    let before = fs::read(f.db.path())?;
    let science = original_payloads(&f.head)?;
    assert_eq!(
        scratch_report(f.root.path(), &["status"])?["entries"],
        serde_json::json!([])
    );
    assert!(!f.root.path().join(NAMESPACE).exists());
    assert_eq!(fs::read(f.db.path())?, before);
    report(f.root.path(), &["--apply"])?;
    let status = scratch_report(f.root.path(), &["status"])?;
    let entries = status["entries"].as_array().unwrap();
    assert_eq!(entries.len(), 2);
    assert!(
        entries
            .iter()
            .all(|e| e["state"] == "discarded" && e["action"] == "already_removed")
    );
    assert_eq!(original_payloads(&f.head)?, science);
    assert!(f.db.verify_generation_head(&f.head)?);
    let rejected = Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(f.root.path())
        .args([
            "storage",
            "--shared-root",
            "unused",
            "scratch",
            "gc",
            "--apply",
        ])
        .output()?;
    assert!(!rejected.status.success());
    assert_eq!(original_payloads(&f.head)?, science);
    Ok(())
}

#[cfg(unix)]
#[test]
fn killed_real_hdf5_conversion_is_reversibly_cleaned_and_retries_without_changing_science()
-> Result<()> {
    let mut f = fixture(false)?;
    let earlier = f.head.clone();
    let earlier_science = original_payloads(&earlier)?;
    f.head = producer::publish_evidence(&f.db, true, true, Some(20_000))?;
    let science = original_payloads(&f.head)?;
    let mut child = Worker(
        Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(f.root.path())
            .args([
                "storage",
                "migrate-formats",
                "--apply",
                "--generation",
                &f.head.generation_id,
            ])
            .stdout(Stdio::null())
            .stderr(Stdio::from(fs::File::create(
                f.root.path().join("conversion-worker.log"),
            )?))
            .spawn()?,
    );
    let started = Instant::now();
    let (id, prefix) = loop {
        let live = f.root.path().join(NAMESPACE).join("live");
        let mut observed = None;
        if let Ok(entries) = fs::read_dir(&live) {
            for entry in entries {
                let entry = entry?;
                let path = entry.path().join("values.h5");
                if path.metadata().is_ok_and(|m| m.len() > 0) {
                    observed = Some((entry.file_name().to_string_lossy().into_owned(), path));
                    break;
                }
            }
        }
        if let Some((id, path)) = observed {
            ensure!(unsafe { libc::kill(child.0.id() as libc::pid_t, libc::SIGSTOP) } == 0);
            // WNOWAIT retains the unreaped PID even if it exited before the
            // stop; Child stays the sole reaper and its PID cannot be reused.
            let mut status: libc::siginfo_t = unsafe { std::mem::zeroed() };
            ensure!(
                unsafe {
                    libc::waitid(
                        libc::P_PID,
                        child.0.id() as libc::id_t,
                        &mut status,
                        libc::WSTOPPED | libc::WEXITED | libc::WNOWAIT,
                    )
                } == 0
            );
            ensure!(status.si_code == libc::CLD_STOPPED);
            if let Ok(bytes) = fs::read(&path)
                && !bytes.is_empty()
            {
                break (id, bytes);
            }
            ensure!(unsafe { libc::kill(child.0.id() as libc::pid_t, libc::SIGCONT) } == 0);
        }
        if let Some(status) = child.0.try_wait()? {
            bail!(
                "conversion exited before its genuine HDF5-write checkpoint: {status}\n{}",
                fs::read_to_string(f.root.path().join("conversion-worker.log"))?
            );
        }
        ensure!(
            started.elapsed() < Duration::from_secs(30),
            "conversion never reached a genuine partial HDF5 write"
        );
        std::thread::sleep(Duration::from_millis(5));
    };
    child.0.kill()?;
    child.0.wait()?;
    let preview = scratch_report(f.root.path(), &["gc"])?;
    let entry = preview["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["operation_id"] == id)
        .unwrap();
    assert_eq!(entry["action"], "trash");
    let live = f
        .root
        .path()
        .join(NAMESPACE)
        .join("live")
        .join(&id)
        .join("values.h5");
    assert_eq!(fs::read(&live)?, prefix);
    let trashed = scratch_report(
        f.root.path(),
        &["gc", "--apply", "--trash-days", "0", "--purge-expired"],
    )?;
    assert!(
        trashed["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["operation_id"] == id && e["state"] == "trashed")
    );
    assert!(!live.exists());
    assert_eq!(original_payloads(&f.head)?, science);
    scratch_report(f.root.path(), &["restore", &id])?;
    assert_eq!(fs::read(&live)?, prefix);
    let alias = f.root.path().join("restored-matrix-alias.h5");
    std::os::unix::fs::symlink(&live, &alias)?;
    let config_path = ProjectPaths::new(f.root.path()).config_path;
    let config_before = fs::read(&config_path)?;
    for matrix in [&live, &alias] {
        let selected = Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(f.root.path())
            .args(["corr", "--matrix"])
            .arg(matrix)
            .output()?;
        assert!(!selected.status.success());
        assert!(
            String::from_utf8_lossy(&selected.stderr).contains("codec scratch"),
            "{}",
            String::from_utf8_lossy(&selected.stderr)
        );
        assert_eq!(fs::read(&live)?, prefix);
        assert_eq!(fs::read(&config_path)?, config_before);
        assert!(
            f.db.generation_head(rnaa_core::generations::OutputGroup::Corr, f.db.project_id())?
                .is_none()
        );
        assert_eq!(
            Connection::open(f.db.path())?.query_row(
                "SELECT COUNT(*) FROM job_attempts WHERE stage='corr'",
                [],
                |r| r.get::<_, i64>(0)
            )?,
            0
        );
    }
    // A completed restore is idempotent and cannot become an adopted result.
    scratch_report(f.root.path(), &["restore", &id])?;
    scratch_report(f.root.path(), &["gc", "--apply", "--trash-days", "0"])?;
    let purged = scratch_report(f.root.path(), &["gc", "--apply", "--purge-expired"])?;
    assert!(
        purged["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["operation_id"] == id && e["state"] == "purged")
    );
    assert_eq!(original_payloads(&f.head)?, science);
    assert!(f.db.verify_generation_head(&f.head)?);
    let resumed = report(
        f.root.path(),
        &["--apply", "--generation", &f.head.generation_id],
    )?;
    assert_eq!(conversions(&resumed).len(), 2);
    assert!(
        conversions(&resumed)
            .iter()
            .all(|e| e["status"] == "converted" || e["status"] == "reused")
    );
    assert_eq!(original_payloads(&f.head)?, science);
    assert!(f.db.verify_generation_head(&f.head)?);
    assert_eq!(original_payloads(&earlier)?, earlier_science);
    assert_eq!(
        producer::resources(f.root.path())?
            .pool()
            .snapshot()?
            .memory_bytes,
        0
    );
    Ok(())
}
