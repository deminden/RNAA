//! Owned inode and prefix checks survive process interruption without replacement.
use super::*;
#[cfg(unix)]
use std::os::unix::fs::{MetadataExt, OpenOptionsExt, PermissionsExt};
use std::{
    fs::{File, OpenOptions},
    io::{Read, Write},
};
#[cfg(all(test, unix))]
mod tests;

fn directory(path: &Path, create: bool) -> Result<()> {
    match path.symlink_metadata() {
        Ok(m) if !m.is_dir() || m.file_type().is_symlink() => {
            bail!("representation directory must not be a symlink or substituted file")
        }
        Ok(_) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound && create => {
            let mut builder = fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            builder.create(path)?;
            File::open(
                path.parent()
                    .context("representation directory has no parent")?,
            )?
            .sync_all()?;
            Ok(())
        }
        Err(e) => Err(e.into()),
    }
}
fn check_parents(descriptor: &PublishedRepresentation, create_namespace: bool) -> Result<()> {
    let container = descriptor
        .source
        .head
        .payload_path
        .parent()
        .context("representation generation container missing")?;
    // Revalidate every managed parent before accessing the owned namespace.
    let project = container
        .parent()
        .and_then(Path::parent)
        .context("representation project root missing")?;
    let mut path = project.to_path_buf();
    directory(&path, false)?;
    for component in container.strip_prefix(project)?.components() {
        path.push(component.as_os_str());
        directory(&path, false)?;
    }
    directory(&container.join("representations"), create_namespace)
}
fn links(path: &Path, expected: u64) -> Result<()> {
    let metadata = path.symlink_metadata()?;
    if !metadata.is_file() || metadata.file_type().is_symlink() {
        bail!("representation payload must be a regular file");
    }
    #[cfg(unix)]
    if metadata.nlink() != expected {
        bail!("representation has unexpected hardlinks; preserve all copies");
    }
    Ok(())
}
pub(super) fn verify_candidate(
    candidate: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    links(Path::new(&candidate.path), 1)?;
    if !candidate.matches_file_checked(check)? {
        bail!("verified conversion candidate changed before publication");
    }
    Ok(())
}
pub(super) fn create_owned(
    descriptor: &PublishedRepresentation,
) -> Result<(FileIdentity, FileIdentity)> {
    check_parents(descriptor, true)?;
    let dir = descriptor.directory();
    // Never adopt an existing unindexed directory, even when it is empty.
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.create(&dir).context(
        "representation intent has an unexpected existing operation directory; preserve it",
    )?;
    let directory = FileIdentity::capture(&dir, true)?;
    File::open(dir.parent().unwrap())?.sync_all()?;
    let part = dir.join("values.part");
    let mut options = OpenOptions::new();
    options.read(true).write(true).create_new(true);
    #[cfg(unix)]
    options.mode(0o600).custom_flags(libc::O_NOFOLLOW);
    let output = options.open(&part)?;
    let file = FileIdentity::from_metadata(&output.metadata()?, false)?;
    output.sync_all()?;
    File::open(&dir)?.sync_all()?;
    if directory != FileIdentity::capture(&dir, true)?
        || file != FileIdentity::capture(&part, false)?
    {
        bail!("representation creation was substituted before recording ownership");
    }
    links(&part, 1)?;
    Ok((directory, file))
}
fn validate_directory(association: &Association) -> Result<()> {
    check_parents(&association.descriptor, false)?;
    let dir = association.descriptor.directory();
    if Some(FileIdentity::capture(&dir, true)?) != association.directory {
        bail!("representation operation directory identity changed");
    }
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        if !matches!(
            entry.file_name().to_str(),
            Some("values.part" | "values.h5")
        ) || !entry.file_type()?.is_file()
        {
            bail!("representation operation contains unexpected entries; preserve it");
        }
    }
    Ok(())
}
fn verify_file(
    association: &Association,
    path: &Path,
    nlink: u64,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    links(path, nlink)?;
    if Some(FileIdentity::capture(path, false)?) != association.file {
        bail!("representation output inode changed");
    }
    let witness = ManifestArtifact {
        path: path.display().to_string(),
        ..association.descriptor.conversion.derived.clone()
    };
    if !witness.matches_file_checked(check)? {
        bail!("representation derived bytes changed");
    }
    links(path, nlink)?;
    if Some(FileIdentity::capture(path, false)?) != association.file {
        bail!("representation output inode changed during verification");
    }
    if !path.metadata()?.permissions().readonly() {
        bail!("published representation must be read-only");
    }
    Ok(())
}
pub(super) fn verify_committed(
    association: &Association,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    validate_directory(association)?;
    let dir = association.descriptor.directory();
    if dir.join("values.part").symlink_metadata().is_ok() {
        bail!("published representation retains an unfinished file");
    }
    verify_file(association, &dir.join("values.h5"), 1, check)
}
pub(super) fn complete(
    association: &Association,
    candidate: &ManifestArtifact,
    original: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    validate_directory(association)?;
    let dir = association.descriptor.directory();
    let part = dir.join("values.part");
    let target = dir.join("values.h5");
    let has_part = part.symlink_metadata().is_ok();
    let has_target = target.symlink_metadata().is_ok();
    if has_target {
        let nlink = if has_part { 2 } else { 1 };
        verify_file(association, &target, nlink, check)?;
        if has_part {
            verify_file(association, &part, 2, check)?;
            check()?;
            fs::remove_file(&part)?;
            File::open(&dir)?.sync_all()?;
        }
        return verify_committed(association, check);
    }
    if !has_part {
        bail!("owned representation staging file disappeared; preserve the intent");
    }
    links(&part, 1)?;
    if Some(FileIdentity::capture(&part, false)?) != association.file {
        bail!("owned representation staging inode changed");
    }
    if !part.metadata()?.permissions().readonly() {
        check()?;
        let mut options = OpenOptions::new();
        options.read(true).write(true);
        #[cfg(unix)]
        options.custom_flags(libc::O_NOFOLLOW);
        let mut output = options.open(&part)?;
        let opened = output.metadata()?;
        if Some(FileIdentity::from_metadata(&opened, false)?) != association.file {
            bail!("opened representation prefix differs from its recorded inode");
        }
        #[cfg(unix)]
        if opened.nlink() != 1 {
            bail!("opened representation prefix has unexpected hardlinks");
        }
        let length = opened.len();
        if length > candidate.bytes {
            bail!("representation staging exceeds the verified candidate");
        }
        let mut input = candidate.reader_checked(check)?;
        let mut expected = [0u8; 64 * 1024];
        let mut prefix = [0u8; 64 * 1024];
        let mut offset = 0u64;
        loop {
            check()?;
            let n = input.read(&mut expected)?;
            if n == 0 {
                break;
            }
            let retained = length.saturating_sub(offset).min(n as u64) as usize;
            if retained > 0 {
                output.read_exact(&mut prefix[..retained])?;
                if prefix[..retained] != expected[..retained] {
                    bail!(
                        "interrupted representation prefix differs from verified conversion; preserve it"
                    );
                }
            }
            output.write_all(&expected[retained..n])?;
            offset = offset
                .checked_add(n as u64)
                .context("representation copy size overflow")?;
        }
        input.finish()?;
        if offset != candidate.bytes {
            bail!("representation copy length changed");
        }
        #[cfg(unix)]
        let mut permissions = fs::Permissions::from_mode(
            Path::new(&original.path).metadata()?.permissions().mode() & 0o444,
        );
        #[cfg(not(unix))]
        let mut permissions = output.metadata()?.permissions();
        permissions.set_readonly(true);
        output.set_permissions(permissions)?;
        output.sync_all()?;
        File::open(&dir)?.sync_all()?;
    }
    verify_file(association, &part, 1, check)?;
    check()?;
    // Installation cannot overwrite another name. Two known links are recoverable
    // only while both names still identify this exact owned, authenticated inode.
    fs::hard_link(&part, &target)?;
    File::open(&dir)?.sync_all()?;
    check()?;
    verify_file(association, &target, 2, check)?;
    verify_file(association, &part, 2, check)?;
    fs::remove_file(&part)?;
    File::open(&dir)?.sync_all()?;
    verify_committed(association, check)
}
