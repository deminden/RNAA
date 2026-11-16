use super::*;

#[cfg(unix)]
#[test]
fn missing_alias_during_substitution_is_reported_as_changed_without_admitting_replacement()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let original = root.path().join("original");
    let replacement = root.path().join("replacement");
    let alias = root.path().join("alias");
    fs::create_dir(&original)?;
    fs::create_dir(&replacement)?;
    std::os::unix::fs::symlink(&original, &alias)?;
    let io = ConversionIo::capture(root.path(), &alias)?;
    let work = scratch_work(root.path())?;
    fs::remove_file(&alias)?;
    for error in [io.validate().unwrap_err(), io.check_io().unwrap_err()] {
        assert!(
            format!("{error:#}").contains("destination changed"),
            "{error:#}"
        );
        assert!(
            error.downcast_ref::<std::io::Error>().is_some(),
            "keep the underlying filesystem cause"
        );
    }
    assert!(io.output(&work, 16 * 1024 * 1024).is_err());
    std::os::unix::fs::symlink(&replacement, &alias)?;
    assert!(io.validate().is_err());
    assert!(io.output(&work, 16 * 1024 * 1024).is_err());
    assert_eq!(fs::read_dir(&original)?.count(), 0);
    assert_eq!(fs::read_dir(&replacement)?.count(), 0);
    Ok(())
}

#[cfg(unix)]
#[test]
fn private_staging_precedes_payload_creation_and_rejects_broadened_permissions() -> Result<()> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    use std::os::unix::fs::PermissionsExt;
    let root = tempfile::tempdir()?;
    let io = ConversionIo::capture(root.path(), root.path())?;
    let work = scratch_work(root.path())?;
    let output = io.output(&work, 16 * 1024 * 1024)?;
    assert_eq!(fs::metadata(output.path())?.permissions().mode() & 0o077, 0);
    let path = output.path().join("values.h5");
    let rows = vec!["g".into()];
    let columns = vec!["s".into()];
    let labels = MatrixPlan::labels_size(&rows, &columns, None)?;
    let plan = MatrixPlan::new(1, 1, MatrixKind::Counts, false, labels)?;
    let mut writer = MatrixWriter::create_checked(
        &path,
        plan,
        plan.output_bytes,
        &|file| {
            output.created(file)?;
            assert_eq!(file.metadata()?.len(), 0);
            assert_eq!(file.metadata()?.permissions().mode() & 0o077, 0);
            Ok(())
        },
        &|| output.validate(&path),
    )?;
    writer.push_u32(&[1], &|| output.validate(&path))?;
    writer.finish(&rows, &columns, None, &|| output.validate(&path))?;
    output.finish(&path)?;
    fs::set_permissions(&path, fs::Permissions::from_mode(0o644))?;
    assert!(output.validate(&path).is_err());
    fs::set_permissions(&path, fs::Permissions::from_mode(0o600))?;
    fs::set_permissions(output.path(), fs::Permissions::from_mode(0o755))?;
    assert!(output.validate(&path).is_err());
    Ok(())
}

#[test]
fn replaced_destination_is_refused_before_any_staged_file_is_created() -> Result<()> {
    let root = tempfile::tempdir()?;
    let stage = root.path().join("stage");
    fs::create_dir(&stage)?;
    let io = ConversionIo::capture(root.path(), &stage)?;
    fs::rename(&stage, root.path().join("original-stage"))?;
    fs::create_dir(&stage)?;
    let work = scratch_work(root.path())?;
    assert!(io.output(&work, 16 * 1024 * 1024).is_err());
    assert_eq!(fs::read_dir(&stage)?.count(), 0);
    Ok(())
}

#[test]
fn substituted_owned_staging_directory_is_preserved_during_error_cleanup() -> Result<()> {
    let root = tempfile::tempdir()?;
    let io = ConversionIo::capture(root.path(), root.path())?;
    let work = scratch_work(root.path())?;
    let output = io.output(&work, 16 * 1024 * 1024)?;
    let path = output.path().to_path_buf();
    fs::rename(&path, root.path().join("saved-owned-directory"))?;
    fs::create_dir(&path)?;
    fs::write(path.join("unexpected"), b"preserve")?;
    assert!(output.validate(&path.join("values.h5")).is_err());
    drop(output);
    assert_eq!(fs::read(path.join("unexpected"))?, b"preserve");
    Ok(())
}

#[test]
fn rejected_created_descriptor_has_no_header_bytes_and_existing_files_are_not_truncated()
-> Result<()> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    let root = tempfile::tempdir()?;
    let path = root.path().join("values.h5");
    let plan = MatrixPlan::new(1, 1, MatrixKind::Counts, false, 2)?;
    let result = MatrixWriter::create_checked(
        &path,
        plan,
        plan.output_bytes,
        &|file| {
            assert_eq!(file.metadata()?.len(), 0);
            bail!("reject actual descriptor before first write")
        },
        &|| Ok(()),
    );
    let Err(error) = result else {
        bail!("unadmitted descriptor accepted")
    };
    assert!(format!("{error:#}").contains("before first write"));
    assert_eq!(fs::metadata(&path)?.len(), 0);
    fs::write(&path, b"existing bytes")?;
    assert!(
        MatrixWriter::create_checked(&path, plan, plan.output_bytes, &|_| Ok(()), &|| Ok(()))
            .is_err()
    );
    assert_eq!(fs::read(&path)?, b"existing bytes");
    Ok(())
}

#[cfg(target_os = "linux")]
#[test]
fn an_actual_created_file_on_another_filesystem_is_refused_before_copying() -> Result<()> {
    let project = tempfile::tempdir_in("/tmp")?;
    let other = tempfile::tempdir_in("/dev/shm")?;
    let destination = Directory::capture(project.path())?;
    let file = tempfile::tempfile_in(other.path())?;
    assert_ne!(
        identity(&file.metadata()?)?.0,
        destination.device,
        "qualification requires separate /tmp and /dev/shm filesystems"
    );
    let error = destination.file(&file).unwrap_err();
    assert!(format!("{error:#}").contains("unadmitted filesystem"));
    assert_eq!(file.metadata()?.len(), 0);
    Ok(())
}

fn scratch_work(root: &Path) -> Result<rnaa_core::resources::ResourceReservation> {
    use rnaa_core::resources::*;
    let pool = ResourcePool::open(&root.join("pool"))?;
    let request = ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 128 * 1024 * 1024,
        disks: vec![DiskRequest {
            path: root.into(),
            bytes: 32 * 1024 * 1024,
        }],
    };
    match pool.try_reserve(
        PoolLimits {
            cpu_threads: 4,
            memory_bytes: 1024 * 1024 * 1024,
            disk_headroom_bytes: 0,
        },
        ReservationOwner {
            project_root: root.canonicalize()?,
            attempt_id: "test-scratch".into(),
            stage: "test".into(),
            run_accession: None,
        },
        request,
    )? {
        Admission::Granted(work) => Ok(work),
        Admission::Wait(wait) => bail!("unexpected test resource wait: {wait:?}"),
    }
}
