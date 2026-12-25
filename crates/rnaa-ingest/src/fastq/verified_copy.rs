//! Stage downloaded payloads together and authenticate FASTQ during decoding.
use super::{FastqLimits, layout, plan};
use crate::http_transfer::PrivateTransferFile;
use crate::joined::JoinedMates;
use anyhow::{Context, Result, ensure};
#[cfg(unix)]
use rnaa_runtime::file_identity::InodeIdentity;
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact,
    error::{Condition, tag},
};
use std::{
    cell::Cell,
    collections::{BTreeMap, BTreeSet},
    fs::{self, OpenOptions},
    io::{ErrorKind, Read},
    path::{Path, PathBuf},
};

#[cfg(any(target_os = "linux", target_os = "macos"))]
mod private;

/// `joined` receives the pattern of joined mates, if a single file has it.
/// Return installed file records, or no records if a required protected descriptor is unavailable.
pub(crate) fn stage_download_group(
    files: &[ManifestArtifact],
    fastq: Option<(LibraryLayout, [FastqLimits; 2])>,
    target: &Path,
    private: Option<&mut BTreeMap<PathBuf, PrivateTransferFile>>,
    required_private: &BTreeSet<PathBuf>,
    joined: &Cell<Option<JoinedMates>>,
    fence: &Fence<'_>,
) -> Result<Option<Vec<ManifestArtifact>>> {
    fence.poll()?;
    let lanes = fastq
        .map(|(layout, limits)| {
            for limit in limits {
                limit.validate()?;
            }
            Ok::<_, anyhow::Error>((layout::inspect(layout, files)?, limits))
        })
        .transpose()?;
    let group = Group::new(target, fence)?;
    let verify = |witnesses: &[ManifestArtifact]| {
        // Opaque archives are verified against the transfer digest during
        // publication. FASTQ already reads the installed files for validation.
        if let Some((lanes, limits)) = &lanes {
            joined.set(plan::scan_with(
                lanes,
                *limits,
                fence,
                |index| Ok((files[index].path(), witnesses[index].reader_checked(fence)?)),
                drop,
            )?);
        }
        Ok(())
    };
    #[cfg(target_os = "macos")]
    if let Some(private) = private {
        match rnaa_storage::filesystem::type_name(&group.staged).as_deref() {
            Some("apfs") => {
                return group.install_private_and_verify(files, private, required_private, verify);
            }
            Some("hfs")
                if lanes.is_none() && required_private.is_empty() && !private.is_empty() =>
            {
                return group.install_hfs_archives(files, private).map(Some);
            }
            _ => {}
        }
    }
    #[cfg(target_os = "linux")]
    if let Some(private) = private.filter(|files| !files.is_empty()) {
        return group.install_private_and_verify(files, private, required_private, verify);
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    let _ = private;
    let Some(witnesses) = group.stage_files(files, required_private, |_, _, _| Ok(false))? else {
        return Ok(None);
    };
    group.install_and_verify(&witnesses, || Ok(()), verify)?;
    Ok(Some(witnesses))
}

struct Group<'a> {
    _root: tempfile::TempDir,
    #[cfg(unix)]
    identity: InodeIdentity,
    staged: PathBuf,
    target: &'a Path,
    fence: &'a Fence<'a>,
}

impl<'a> Group<'a> {
    fn new(target: &'a Path, fence: &'a Fence<'a>) -> Result<Self> {
        let parent = target
            .parent()
            .context("download destination has no parent")?;
        fs::create_dir_all(parent)?;
        let root = tempfile::tempdir_in(parent)?;
        let staged = root.path().join("payload");
        fs::create_dir(&staged)?;
        Ok(Self {
            _root: root,
            #[cfg(unix)]
            identity: InodeIdentity::of(&staged.symlink_metadata()?),
            staged,
            target,
            fence,
        })
    }

    fn stage_files(
        &self,
        files: &[ManifestArtifact],
        required_private: &BTreeSet<PathBuf>,
        mut try_clone: impl FnMut(&ManifestArtifact, &Path, &ManifestArtifact) -> Result<bool>,
    ) -> Result<Option<Vec<ManifestArtifact>>> {
        let mut witnesses = Vec::with_capacity(files.len());
        for source in files {
            self.fence.poll()?;
            let name = source
                .path()
                .file_name()
                .context("download has no basename")?;
            let path = self.staged.join(name);
            let witness = source.at_path(&self.target.join(name));
            if !try_clone(source, &path, &witness)? {
                if required_private.contains(source.path()) {
                    return Ok(None);
                }
                copy_file(source, &path, self.fence)?;
            }
            witnesses.push(witness);
        }
        Ok(Some(witnesses))
    }

    fn install_and_verify(
        &self,
        witnesses: &[ManifestArtifact],
        after_install: impl FnOnce() -> Result<()>,
        verify: impl FnOnce(&[ManifestArtifact]) -> Result<()>,
    ) -> Result<()> {
        #[cfg(unix)]
        fs::File::open(&self.staged)?.sync_all()?;
        self.fence.check_now()?;
        self.verify_directory(&self.staged)?;
        fs::rename(&self.staged, self.target)?;

        // The installed group is still private. Verify at its final name so
        // sealing can reuse the digest of the protected file.
        let result = after_install()
            .and_then(|()| verify(witnesses))
            .and_then(|()| self.verify_directory(self.target))
            .and_then(|()| self.fence.check_now());
        if let Err(error) = result {
            // Prefer cancellation that arrived while verifying the group,
            // after first returning the staged payload to its private directory.
            self.verify_directory(self.target)
                .with_context(|| format!("cannot discard the failed download group: {error:#}"))?;
            fs::rename(self.target, &self.staged)
                .context("could not discard the failed download group")?;
            self.fence.poll()?;
            return Err(error);
        }
        #[cfg(unix)]
        fs::File::open(
            self.target
                .parent()
                .context("download destination has no parent")?,
        )?
        .sync_all()?;
        Ok(())
    }

    fn verify_directory(&self, path: &Path) -> Result<()> {
        let named = path.symlink_metadata()?;
        ensure!(
            named.is_dir(),
            "download staging path is not a directory: {}",
            path.display()
        );
        #[cfg(unix)]
        {
            ensure!(
                self.identity == InodeIdentity::of(&named),
                "download staging directory changed: {}",
                path.display()
            );
        }
        Ok(())
    }
}

fn copy_file(source: &ManifestArtifact, target: &Path, fence: &Fence<'_>) -> Result<()> {
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NONBLOCK);
    }
    let changed = || {
        tag(
            anyhow::anyhow!("download source changed while staging: {}", source.path),
            Condition::InputChanged,
        )
    };
    let mut input = options.open(&source.path).map_err(|error| {
        if error.kind() == ErrorKind::NotFound {
            changed().context(error)
        } else {
            error.into()
        }
    })?;
    let metadata = input.metadata()?;
    if !metadata.is_file() || metadata.len() != source.bytes {
        return Err(changed());
    }
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o400);
    }
    let mut output = options.open(target)?;
    #[cfg(target_os = "linux")]
    if rnaa_storage::filesystem::try_reflink(&input, &output)? {
        if output.metadata()?.len() != source.bytes {
            return Err(changed());
        }
        fence.poll()?;
        output.sync_all()?;
        return Ok(());
    }
    if !rnaa_storage::filesystem::copy_prefix(&mut input, &mut output, source.bytes, fence)?
        || input.read(&mut [0])? != 0
    {
        return Err(changed());
    }
    output.sync_all()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{
        ArtifactKind,
        error::{Condition, condition, tag},
    };
    use std::io::Write;

    fn input(path: &Path, kind: ArtifactKind) -> Result<ManifestArtifact> {
        ManifestArtifact::snapshot(kind.as_str(), path)
    }

    #[test]
    fn copy_fallback_keeps_the_staged_clone() -> Result<()> {
        let root = tempfile::tempdir()?;
        let first = root.path().join("first.fastq");
        let second = root.path().join("second.fastq");
        fs::write(&first, b"@read/1\nACGT\n+\nIIII\n")?;
        fs::write(&second, b"@read/2\nTGCA\n+\nIIII\n")?;
        let files = [
            input(&first, ArtifactKind::FastqR1)?,
            input(&second, ArtifactKind::FastqR2)?,
        ];
        let target = root.path().join("unpublished");
        let fence = Fence::never();
        let group = Group::new(&target, &fence)?;
        let witnesses = group
            .stage_files(&files, &BTreeSet::new(), |source, destination, _| {
                if source.path == first {
                    fs::rename(&first, destination)?;
                    return Ok(true);
                }
                Ok(false)
            })?
            .expect("staging allowed to copy the second file");
        group.install_and_verify(
            &witnesses,
            || Ok(()),
            |witnesses| {
                for witness in witnesses {
                    assert!(witness.matches_file()?);
                }
                Ok(())
            },
        )?;
        Ok(())
    }

    #[test]
    fn staging_a_multichunk_archive_creates_a_private_independent_file() -> Result<()> {
        let root = tempfile::tempdir()?;
        let source = root.path().join("archive.sra");
        let output = root.path().join("staged.sra");
        let mut bytes = vec![31; 3 * 1024 * 1024 + 9];
        bytes[1024 * 1024] = 17;
        bytes[2 * 1024 * 1024] = 53;
        fs::write(&source, &bytes)?;
        let witness = input(&source, ArtifactKind::Sra)?;
        copy_file(&witness, &output, &Fence::never())?;
        fs::write(&source, vec![0; bytes.len()])?;
        assert_eq!(fs::read(&output)?, bytes);
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let destination = output.symlink_metadata()?;
            assert!(destination.permissions().readonly());
            assert_eq!(destination.nlink(), 1);
            assert_ne!(destination.ino(), source.symlink_metadata()?.ino());
        }
        Ok(())
    }

    #[test]
    fn archive_staging_enforces_copy_admission_and_source_size() -> Result<()> {
        let root = tempfile::tempdir()?;
        let source = root.path().join("input.sra");
        fs::write(&source, b"archive bytes")?;
        let files = [input(&source, ArtifactKind::Sra)?];
        let target = root.path().join("published");
        let fence = Fence::never();
        let group = Group::new(&target, &fence)?;
        let required = BTreeSet::from([source.clone()]);
        assert!(
            group
                .stage_files(&files, &required, |_, _, _| Ok(false))?
                .is_none()
        );
        assert_eq!(group.staged.read_dir()?.count(), 0);
        assert!(!target.exists());
        drop(group);
        let installed = stage_download_group(
            &files,
            None,
            &target,
            None,
            &BTreeSet::new(),
            &Cell::default(),
            &fence,
        )?
        .context("archive copy did not install its file")?;
        assert_eq!(installed, [files[0].at_path(&target.join("input.sra"))]);
        assert_eq!(fs::read(target.join("input.sra"))?, fs::read(&source)?);
        let refused = root.path().join("refused");
        for bytes in [b"archive".as_slice(), b"archive bytes!"] {
            fs::write(&source, bytes)?;
            let error = stage_download_group(
                &files,
                None,
                &refused,
                None,
                &BTreeSet::new(),
                &Cell::default(),
                &fence,
            )
            .unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InputChanged));
            assert!(!refused.exists());
        }
        Ok(())
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn apfs_clone_rolls_back_after_cancellation_under_final_name() -> Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let root = tempfile::tempdir()?;
        if rnaa_storage::filesystem::type_name(root.path()).as_deref() != Some("apfs") {
            return Ok(());
        }
        let path = root.path().join("reads.fastq");
        let bytes = b"@read\nACGT\n+\nIIII\n";
        fs::write(&path, bytes)?;
        let witness = input(&path, ArtifactKind::FastqSingle)?;
        let target = root.path().join("unpublished");
        let output = target.join("reads.fastq");
        let probe = || -> Result<()> {
            if output.exists() {
                assert!(fs::metadata(&output)?.permissions().readonly());
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let copy = |fence: &Fence<'_>| {
            stage_download_group(
                std::slice::from_ref(&witness),
                Some((LibraryLayout::Single, [FastqLimits::default(); 2])),
                &target,
                Some(&mut BTreeMap::new()),
                &BTreeSet::new(),
                &Cell::default(),
                fence,
            )
        };
        assert_eq!(
            condition(&copy(&Fence::unthrottled(&probe)).unwrap_err()),
            Some(Condition::Cancelled)
        );
        assert!(!target.exists());

        let installed = copy(&Fence::never())?.context("FASTQ clone was unavailable")?;
        let changed = b"@read\nTGCA\n+\nIIII\n";
        fs::write(&path, changed)?;
        assert_eq!(fs::read(&output)?, bytes);
        let protected = fs::metadata(&output)?.permissions();
        assert!(protected.readonly());
        let [cloned] = installed.as_slice() else {
            panic!("expected one installed FASTQ");
        };
        assert_eq!(*cloned, witness.at_path(&output));
        assert!(cloned.matches_file()?);
        fs::set_permissions(
            &output,
            fs::Permissions::from_mode(protected.mode() | 0o200),
        )?;
        fs::write(&output, changed)?;
        fs::set_permissions(&output, protected)?;
        assert!(!cloned.matches_file()?);
        Ok(())
    }

    #[test]
    fn streamed_copy_preserves_member_bytes_and_rolls_back_invalid_groups() -> Result<()> {
        let root = tempfile::tempdir()?;
        let r1 = root.path().join("reads_R1.fastq.gz");
        let r2 = root.path().join("reads_R2.fastq");
        for (index, sequence) in [(1, "ACGT"), (2, "ATGC")] {
            let target = fs::OpenOptions::new().create(true).append(true).open(&r1)?;
            let mut out = flate2::write::GzEncoder::new(target, flate2::Compression::fast());
            writeln!(out, "@read{index}/1\r\n{sequence}\r\n+\r\nIIII\r")?;
            out.finish()?;
        }
        let read2 = b"@read1/2\nACGT\n+\nIIII\n@read2/2\nATGC\n+\nIIII";
        fs::write(&r2, read2)?;
        let files = [
            input(&r1, ArtifactKind::FastqR1)?,
            input(&r2, ArtifactKind::FastqR2)?,
        ];
        let fence = Fence::never();
        let stage = |files: &[ManifestArtifact], target: &Path, limits, fence: &Fence<'_>| {
            stage_download_group(
                files,
                Some((LibraryLayout::Paired, [limits; 2])),
                target,
                None,
                &BTreeSet::new(),
                &Cell::default(),
                fence,
            )
        };
        let target = root.path().join("published");
        let installed = stage(&files, &target, FastqLimits::default(), &fence)?
            .context("paired FASTQ copy did not install its files")?;
        assert_eq!(
            installed,
            files
                .each_ref()
                .map(|file| file.at_path(&target.join(file.path().file_name().unwrap())))
        );
        assert_eq!(
            fs::read(target.join(r1.file_name().unwrap()))?,
            fs::read(&r1)?
        );
        assert_eq!(fs::read(target.join(r2.file_name().unwrap()))?, read2);

        let refused = root.path().join("refused");
        let assert_refusal = |files: &[ManifestArtifact], limits, fence: &Fence<'_>, expected| {
            let error = stage(files, &refused, limits, fence).unwrap_err();
            assert_eq!(condition(&error), Some(expected));
            assert!(!refused.exists());
        };
        let limited = FastqLimits {
            max_decoded_bytes: Some(read2.len() as u64),
            ..Default::default()
        };
        assert_refusal(&files, limited, &fence, Condition::ResourceRefused);

        let check = || {
            for entry in fs::read_dir(root.path())? {
                let staged = entry?.path().join("payload").join(r1.file_name().unwrap());
                if fs::metadata(staged).is_ok_and(|metadata| metadata.len() > 0) {
                    return Err(tag(
                        anyhow::anyhow!("cancelled verified FASTQ staging"),
                        Condition::Cancelled,
                    ));
                }
            }
            if fs::metadata(refused.join(r1.file_name().unwrap()))
                .is_ok_and(|metadata| metadata.len() > 0)
            {
                return Err(tag(
                    anyhow::anyhow!("cancelled verified FASTQ staging"),
                    Condition::Cancelled,
                ));
            }
            Ok(())
        };
        let cancel = Fence::with_interval(&check, std::time::Duration::ZERO);
        let default = FastqLimits::default();
        assert_refusal(&files, default, &cancel, Condition::Cancelled);

        for bytes in [
            read2[..read2.len() - 1].to_vec(),
            [read2.as_slice(), b"!"].concat(),
        ] {
            fs::write(&r2, bytes)?;
            assert_refusal(&files, default, &fence, Condition::InputChanged);
        }
        let mut changed = *read2;
        changed[9] = b'T'; // Same length and IDs, with a valid changed sequence.
        fs::write(&r2, changed)?;
        assert_refusal(&files, default, &fence, Condition::InputChanged);

        changed[5] = b'9';
        fs::write(&r2, changed)?;
        let changed_files = [files[0].clone(), input(&r2, ArtifactKind::FastqR2)?];
        assert_refusal(&changed_files, default, &fence, Condition::InvalidInput);
        assert_eq!(fs::read_dir(root.path())?.count(), 3);
        Ok(())
    }

    #[test]
    fn streamed_copy_authenticates_the_installed_bytes() -> Result<()> {
        use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
        let original = b"@r\nACGT\n+\nIIII\n";
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq");
        fs::write(&path, original)?;
        let expected = [input(&path, ArtifactKind::FastqSingle)?];
        let target = root.path().join("unpublished");
        let output = target.join("reads.fastq");
        let changed = AtomicBool::new(false);
        let replace_after_install = || -> Result<()> {
            if output.exists() && !changed.swap(true, Relaxed) {
                #[cfg(unix)]
                assert!(output.metadata()?.permissions().readonly());
                let replacement = root.path().join("replacement");
                fs::write(&replacement, b"@r\nTGCA\n+\nIIII\n")?;
                fs::rename(replacement, &output)?;
            }
            Ok(())
        };
        let error = stage_download_group(
            &expected,
            Some((LibraryLayout::Single, [FastqLimits::default(); 2])),
            &target,
            None,
            &BTreeSet::new(),
            &Cell::default(),
            &Fence::unthrottled(&replace_after_install),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert!(changed.load(Relaxed));
        assert!(!target.exists());
        assert_eq!(fs::read(&path)?, original);
        Ok(())
    }
}
