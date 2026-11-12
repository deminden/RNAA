//! External-tool adapter cases have their own process/descriptor namespace.
#![cfg(unix)]
use anyhow::{Context, Result, bail};
use rnaa_core::subprocess as child;
use rnaa_core::{LibraryLayout, RunState, resources::ReservationOwner};
use rnaa_core::{
    ManifestArtifact, ProjectPaths, RunRecord, resources::ExecutionResources, traits::Extractor,
};
use rnaa_stages::extract::{XsraExtractor, XsraOptions};
use std::{
    fs,
    time::{Duration, Instant},
};
#[path = "extract/owned.rs"]
mod owned;
#[cfg(unix)]
fn fixture(
    body: &[u8],
) -> Result<(
    tempfile::TempDir,
    ProjectPaths,
    ManifestArtifact,
    XsraOptions,
    ExecutionResources,
)> {
    use std::os::unix::fs::PermissionsExt;
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let archive = root.path().join("input.sra");
    fs::write(&archive, body)?;
    let witness = ManifestArtifact::snapshot("SRA", &archive)?;
    let exe = root.path().join("xsra");
    fs::write(
        &exe,
        "#!/bin/sh\ncase \"$1\" in\n--version) printf 'xsra 0.2.29\\n';;\ndescribe) printf '{\"total_spots\":2}';;\ndump) for last do :; done; /bin/cat \"$last\";;\nesac\n",
    )?;
    fs::set_permissions(&exe, fs::Permissions::from_mode(0o700))?;
    let config = rnaa_core::resources::ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 3,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    let resources = ExecutionResources::open(
        &config,
        ReservationOwner {
            project_root: root.path().into(),
            attempt_id: "test".into(),
            stage: "extract".into(),
            run_accession: Some("RUN1".into()),
        },
    )?;
    let options = XsraOptions {
        executable: exe,
        guardian: Some(child::GuardianLaunch {
            executable: std::env::current_exe()?,
            arguments: vec![
                "--exact".into(),
                "guardian_worker".into(),
                "--nocapture".into(),
            ],
        }),
        max_output_bytes: 1024 * 1024,
        timeout: Duration::from_secs(5),
        ..Default::default()
    };
    Ok((root, paths, witness, options, resources))
}
fn run(layout: LibraryLayout) -> RunRecord {
    RunRecord {
        project_id: "project".into(),
        study_accession: "study".into(),
        source_study_accession: None,
        run_accession: "RUN1".into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: layout,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Verified,
        last_error: None,
        updated_at: "now".into(),
    }
}
const SINGLE: &[u8] = b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.0\nTGCA\n+\nJJJJ\n";
const PAIRED: &[u8] = b"@archive.1.1\nACGT\n+\nIIII\n@archive.1.3\nTGCA\n+\nIIII\n@archive.2.1\nACGT\n+\nJJJJ\n@archive.2.3\nTGCA\n+\nJJJJ\n";

#[cfg(unix)]
#[test]
fn complete_single_and_paired_records_are_normalized_and_witnessed() -> Result<()> {
    for (body, layout) in [
        (SINGLE, LibraryLayout::Single),
        (PAIRED, LibraryLayout::Paired),
    ] {
        let (_root, paths, archive, options, resources) = fixture(body)?;
        let files = XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
            .ensure_fastq(&run(layout), &paths)?;
        assert_eq!(
            files.len(),
            if layout == LibraryLayout::Paired {
                2
            } else {
                1
            }
        );
        rnaa_stages::fastq::validate_fastqs(layout, &files, &|| Ok(()))?;
        assert!(fs::read_to_string(&files[0].path)?.starts_with(
            if layout == LibraryLayout::Paired {
                "@RUN1.1/1\n"
            } else {
                "@RUN1.1\n"
            }
        ));
        let manifest: serde_json::Value = serde_json::from_slice(&fs::read(
            paths.root.join("extract/RUN1/rnaa_extract_manifest.json"),
        )?)?;
        assert_eq!(manifest["execution"]["spots"], 2);
        assert_eq!(manifest["input_artifacts"][0]["checksum"], archive.checksum);
        assert_reclaimed(&resources)?;
        assert_eq!(fs::read(&archive.path)?, body);
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn incomplete_invalid_extra_and_ambiguous_biological_records_fail() -> Result<()> {
    for body in [
        b"@archive.1.0\nACGT\n+\nIIII\n".as_slice(),
        b"@archive.1.0\nACGT\n+\n    \n@archive.2.0\nACGT\n+\nIIII\n".as_slice(),
        b"@archive.2.0\nACGT\n+\nIIII\n@archive.1.0\nACGT\n+\nIIII\n".as_slice(),
        b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.1\nACGT\n+\nIIII\n".as_slice(),
        b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.0\nACGT\n+\nIIII\n@archive.3.0\nACGT\n+\nIIII\n"
            .as_slice(),
    ] {
        let (_root, paths, archive, options, resources) = fixture(body)?;
        assert!(
            XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
                .ensure_fastq(&run(LibraryLayout::Single), &paths)
                .is_err()
        );
        assert!(
            !paths
                .root
                .join("extract/RUN1/rnaa_extract_manifest.json")
                .exists()
        );
        assert_reclaimed(&resources)?;
    }
    let (_root, paths, archive, options, resources) = fixture(SINGLE)?;
    assert!(
        XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
            .ensure_fastq(&run(LibraryLayout::Paired), &paths)
            .is_err()
    );
    Ok(())
}

#[cfg(unix)]
#[test]
fn output_cap_cancellation_and_existing_attempt_never_produce_a_success_manifest() -> Result<()> {
    let (_root, paths, archive, mut options, resources) = fixture(SINGLE)?;
    options.max_output_bytes = 5;
    assert!(
        XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
            .ensure_fastq(&run(LibraryLayout::Single), &paths)
            .is_err()
    );
    assert!(
        !paths
            .root
            .join("extract/RUN1/rnaa_extract_manifest.json")
            .exists()
    );
    assert_reclaimed(&resources)?;
    let (_root, paths, archive, options, resources) = fixture(SINGLE)?;
    let marker = paths.root.join("extract/RUN1/old");
    fs::create_dir_all(marker.parent().unwrap())?;
    fs::write(&marker, b"preserved")?;
    assert!(
        XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
            .ensure_fastq(&run(LibraryLayout::Single), &paths)
            .is_err()
    );
    assert_eq!(fs::read(marker)?, b"preserved");
    assert!(
        XsraExtractor::new(&archive, &options, &resources, &|| bail!("cancelled"))
            .ensure_fastq(&run(LibraryLayout::Single), &paths)
            .is_err()
    );
    assert_reclaimed(&resources)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn insufficient_stream_capacity_fails_before_output_creation() -> Result<()> {
    let (_root, paths, archive, options, _resources) = fixture(SINGLE)?;
    let config = rnaa_core::resources::ResourceConfig {
        pool_root: paths.root.join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    let resources = ExecutionResources::open(
        &config,
        ReservationOwner {
            project_root: paths.root.clone(),
            attempt_id: "too-small".into(),
            stage: "extract".into(),
            run_accession: Some("RUN1".into()),
        },
    )?;
    let error = XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
        .ensure_fastq(&run(LibraryLayout::Single), &paths)
        .err()
        .context("stream exceeded its CPU budget")?;
    assert!(
        error
            .downcast_ref::<rnaa_core::resources::ResourceAdmissionError>()
            .is_some()
    );
    assert!(!paths.root.join("extract/RUN1").exists());
    assert_reclaimed(&resources)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn mutations_after_freezing_are_refused_before_success_manifest() -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering};
    let (_root, paths, archive, options, resources) = fixture(SINGLE)?;
    let changed = AtomicBool::new(false);
    let check = || {
        if paths
            .root
            .join("extract/RUN1/RUN1.fastq")
            .metadata()
            .is_ok_and(|m| m.len() > 0)
            && !changed.swap(true, Ordering::SeqCst)
        {
            let body = String::from_utf8(SINGLE.to_vec())?.replace("ACGT", "TCGT");
            fs::write(&archive.path, body)?;
        }
        Ok(())
    };
    assert!(
        XsraExtractor::new(&archive, &options, &resources, &check)
            .ensure_fastq(&run(LibraryLayout::Single), &paths)
            .is_err()
    );
    assert!(changed.load(Ordering::SeqCst));
    assert!(
        !paths
            .root
            .join("extract/RUN1/rnaa_extract_manifest.json")
            .exists()
    );
    assert_reclaimed(&resources)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn operational_caps_and_archive_aliases_do_not_change_the_scientific_request() -> Result<()> {
    let mut requests = Vec::new();
    for altered in [false, true] {
        let (_root, paths, mut archive, mut options, resources) = fixture(SINGLE)?;
        if altered {
            let other = paths.root.join("renamed.sra");
            fs::rename(&archive.path, &other)?;
            archive = ManifestArtifact::snapshot("SRA", &other)?;
            options.max_output_bytes *= 2;
            options.timeout *= 2;
        }
        XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
            .ensure_fastq(&run(LibraryLayout::Single), &paths)?;
        let manifest: serde_json::Value = serde_json::from_slice(&fs::read(
            paths.root.join("extract/RUN1/rnaa_extract_manifest.json"),
        )?)?;
        requests.push(manifest["request_sha256"].clone());
    }
    assert_eq!(requests[0], requests[1]);
    Ok(())
}

#[cfg(unix)]
#[test]
fn read_name_injection_is_rejected_before_creating_private_outputs() -> Result<()> {
    let (_root, paths, archive, options, resources) = fixture(SINGLE)?;
    let long = "a".repeat(241);
    for id in [
        "../outside",
        "space name",
        "line\nname",
        ".",
        "",
        long.as_str(),
    ] {
        let mut selected = run(LibraryLayout::Single);
        selected.run_accession = id.into();
        assert!(
            XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
                .ensure_fastq(&selected, &paths)
                .is_err()
        );
        assert!(!paths.root.join("extract").exists());
    }
    assert_reclaimed(&resources)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn guardian_worker() -> Result<()> {
    if let Some(result) = child::dispatch_guardian() {
        return result;
    }
    Ok(())
}

fn assert_reclaimed(resources: &ExecutionResources) -> Result<()> {
    let start = Instant::now();
    while !resources.pool().snapshot()?.reservations.is_empty() {
        if start.elapsed() > Duration::from_secs(3) {
            bail!("native ownership did not drain after extraction stopped");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    Ok(())
}
