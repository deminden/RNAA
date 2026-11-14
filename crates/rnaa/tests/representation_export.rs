//! Actual CLI routing over real canonical conversion from a controlled historical
//! producer fixture. Native biological workflows are qualified separately.
#[path = "../../rnaa-core/tests/representations/support.rs"]
mod producer;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    generations::{
        GenerationHead,
        representations::{PublishedRepresentation, RepresentationTextLayout},
    },
    resources::{DiskRequest, ExecutionResources, ReservationOwner, ResourceRequest},
};
use rnaa_stages::format_conversion::{TextInspection, TextLayout};
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output, Stdio},
    sync::Arc,
    time::{Duration, Instant},
};
fn command(root: &Path, args: &[&str]) -> Result<Output> {
    Ok(Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .args(args)
        .output()?)
}
fn exported(root: &Path) -> Result<PathBuf> {
    let out = command(root, &["export", "--what", "counts"])?;
    if !out.status.success() {
        bail!("export failed: {}", String::from_utf8_lossy(&out.stderr));
    }
    Ok(PathBuf::from(
        String::from_utf8(out.stdout)?
            .lines()
            .find_map(|s| s.strip_prefix("export\t"))
            .context("export path missing")?,
    ))
}
struct Fixture {
    root: tempfile::TempDir,
    db: Database,
    head: GenerationHead,
    before: PathBuf,
    converted: Vec<PublishedRepresentation>,
    config: ProjectConfig,
}
fn fixture(shared: bool) -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    assert!(command(root.path(), &["init"])?.status.success());
    let paths = ProjectPaths::new(root.path());
    let db = Database::open(root.path())?;
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.resources.cpu_threads = 2;
    config.resources.memory_mb = 1024;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 60;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let head = producer::publish(&db)?;
    let before = exported(root.path())?;
    let resources = producer::resources(root.path())?;
    let metadata = db.representation_metadata_plan()?;
    let staging = tempfile::tempdir_in(root.path())?;
    let codec = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 256 * 1024 * 1024,
        disks: vec![
            DiskRequest {
                path: std::env::temp_dir(),
                bytes: 64 * 1024 * 1024,
            },
            DiskRequest {
                path: staging.path().into(),
                bytes: 64 * 1024 * 1024,
            },
        ],
    };
    let work = Arc::new(resources.reserve(
        "convert",
        metadata.with_publication_work(
            codec,
            root.path(),
            head.payload_path.parent().unwrap(),
            64 * 1024 * 1024,
        )?,
        &|| Ok(()),
    )?);
    let session = db
        .representation_session(metadata, work.clone())?
        .context("fixture conversion busy")?;
    let mut converted = Vec::new();
    for name in ["gene_counts.tsv", "gene_counts_annotated.tsv"] {
        let source = session.source(
            &head.generation_id,
            &head.payload_path.join("de").join(name),
            &|| Ok(()),
        )?;
        let layout = match source.proof().layout() {
            RepresentationTextLayout::Plain => TextLayout::Plain,
            RepresentationTextLayout::GeneAnnotations => TextLayout::GeneAnnotations,
        };
        let inspection = TextInspection::capture(
            source.proof().input(),
            layout,
            session.work_for(TextInspection::request(source.proof().input())?)?,
            root.path(),
            &|| Ok(()),
        )?;
        let plan = inspection.plan(
            session.work_for(inspection.planning_request()?)?,
            root.path(),
            &|| Ok(()),
        )?;
        let verified = plan.convert(
            session.work_for(plan.request(staging.path())?)?,
            root.path(),
            staging.path(),
            &|| Ok(()),
        )?;
        converted.push(verified.publish(&source, &|| Ok(()))?);
    }
    drop(session);
    drop(work);
    drop(staging);
    if shared {
        for local in &converted {
            drop(db.share_representation(
                local.operation_id(),
                &root.path().join("shared"),
                &config.resources,
                &|| Ok(()),
            )?);
        }
    }
    let verify = producer::session(&db, &resources)?;
    for local in &converted {
        verify
            .source(
                &head.generation_id,
                Path::new(&local.conversion().source.path),
                &|| Ok(()),
            )?
            .published(local.operation_id(), &|| Ok(()))?
            .context("published fixture lost local ownership")?
            .verify(&|| Ok(()))?;
    }
    drop(verify);
    Ok(Fixture {
        root,
        db,
        head,
        before,
        converted,
        config,
    })
}
#[test]
fn normal_export_routes_converted_blobs_without_relabeling_originals_or_adding_projections()
-> Result<()> {
    for shared in [false, true] {
        let f = fixture(shared)?;
        let output = exported(f.root.path())?;
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(output.join("export-manifest.json"))?)?;
        assert_eq!(manifest["files"].as_array().unwrap().len(), 3);
        for local in &f.converted {
            let original = &local.conversion().source;
            let name = Path::new(&original.path).file_name().unwrap();
            assert_eq!(
                fs::read(output.join("de").join(name))?,
                fs::read(f.before.join("de").join(name))?
            );
            assert_eq!(
                fs::read(output.join("de").join(name))?,
                fs::read(&original.path)?
            );
            let entry = manifest["files"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["source"]["path"] == original.path)
                .context("logical manifest entry missing")?;
            assert_eq!(entry["source"]["checksum"], original.checksum);
            assert_eq!(
                entry["representation"]["physical"]["checksum"],
                local.conversion().derived.checksum
            );
            assert_ne!(
                entry["source"]["checksum"],
                entry["representation"]["physical"]["checksum"]
            );
            assert_eq!(
                entry["representation"]["operation_id"],
                local.operation_id()
            );
            assert_eq!(
                local
                    .source()
                    .producer_tool_versions()
                    .get("rsdeseq2")
                    .map(String::as_str),
                Some("0.4.0")
            );
            assert!(original.matches_file()?);
        }
        assert!(
            !output
                .join("de/gene_counts_annotated_annotated.tsv")
                .exists()
        );
        assert!(
            !command(
                f.root.path(),
                &["export", "--what", "counts", "--require-current"]
            )?
            .status
            .success()
        );
        assert!(f.db.verify_generation_head(&f.head)?);
    }
    Ok(())
}

struct Worker(std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
#[test]
fn contended_export_waits_without_cpu_or_full_proof_and_cancellation_publishes_nothing()
-> Result<()> {
    for outcome in ["success", "cancel", "source", "descriptor"] {
        let cancel = outcome == "cancel";
        let f = fixture(true)?;
        let paths = ProjectPaths::new(f.root.path());
        let source = &f.converted[0].conversion().derived;
        let lock = fs::OpenOptions::new().read(true).write(true).open(
            f.root
                .path()
                .join("shared/.locks")
                .join(format!("{}.lock", source.checksum)),
        )?;
        lock.try_lock()?;
        // Ignore earlier successful-export logs; only this worker can announce
        // its actual new reader wait in the freshly truncated log.
        fs::write(paths.logs_dir.join("export.log"), b"")?;
        let before = fs::read_dir(&paths.exports_dir)?.count();
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(f.root.path())
                .args(["export", "--what", "counts"])
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()?,
        );
        let started = Instant::now();
        loop {
            if fs::read_to_string(paths.logs_dir.join("export.log"))
                .unwrap_or_default()
                .contains("waiting for representation reader exclusion")
            {
                break;
            }
            assert!(
                worker.0.try_wait()?.is_none(),
                "export exited before reader wait"
            );
            assert!(
                started.elapsed() < Duration::from_secs(20),
                "export did not reach its real contended reader wait"
            );
            std::thread::sleep(Duration::from_millis(10));
        }
        let resources = ExecutionResources::open(
            &f.config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(f.root.path())?,
                attempt_id: "export-reader-observer".into(),
                stage: "observer".into(),
                run_accession: None,
            },
        )?;
        let snapshot = resources.pool().snapshot()?;
        assert_eq!(snapshot.cpu_threads, 0);
        assert_eq!(snapshot.reservations.len(), 1);
        assert_eq!(snapshot.memory_bytes, 512 * 1024);
        assert!(
            snapshot.reservations[0]
                .requested
                .disks
                .iter()
                .all(|d| d.bytes <= 64 * 1024)
        );
        assert_eq!(
            fs::read_dir(&paths.exports_dir)?.count(),
            before,
            "wait created an export directory"
        );
        let changed = if outcome == "source" {
            let source = &f.converted[0].conversion().source;
            let mut bytes = fs::read(&source.path)?;
            bytes[0] ^= 1;
            fs::write(&source.path, &bytes)?;
            Some(bytes)
        } else {
            None
        };
        if outcome == "descriptor" {
            rusqlite::Connection::open(f.db.path())?.execute("UPDATE generation_shared_representations SET descriptor_sha256=?1 WHERE operation_id=?2",rusqlite::params!["f".repeat(64),f.converted[0].operation_id()])?;
        }
        if cancel {
            let current =
                f.db.list_job_attempts(100)?
                    .into_iter()
                    .find(|j| j.stage == "export" && j.state == "RUNNING")
                    .context("active export job missing")?;
            assert!(f.db.cancel_job(&current.attempt_id)?);
        } else {
            drop(lock);
        }
        let status = worker.0.wait()?;
        assert_eq!(status.success(), outcome == "success", "{outcome}");
        assert_eq!(
            fs::read_dir(&paths.exports_dir)?.count(),
            before + usize::from(outcome == "success")
        );
        assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
        if let Some(changed) = changed {
            assert_eq!(fs::read(&f.converted[0].conversion().source.path)?, changed);
            assert!(!f.db.verify_generation_head(&f.head)?);
        } else {
            assert!(f.db.verify_generation_head(&f.head)?);
        }
        assert!(
            f.converted
                .iter()
                .all(|c| c.conversion().derived.matches_file().unwrap_or(false))
        );
    }
    Ok(())
}
