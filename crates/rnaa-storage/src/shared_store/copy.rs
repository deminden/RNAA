//! Durable ownership of private copy prefixes under the exclusive blob lock.
//! Any authenticated identical source can resume; unknown data is never adopted.
use super::*;
use crate::db::{catalog_text, optional_catalog_text};
use crate::filesystem::{open_read_only, sync_parent};
use identity::{RecordedInode, volume_id};
use rnaa_runtime::file_identity::{FileIdentity, InodeIdentity};
#[cfg(unix)]
use std::os::unix::fs::{DirBuilderExt, MetadataExt, OpenOptionsExt};
use std::{
    fs::OpenOptions,
    io::{Read, Write},
};

mod identity;

fn private_named_identity(path: &Path, directory: bool) -> Result<InodeIdentity> {
    private_identity(&path.symlink_metadata()?, directory)
}

fn private_identity(meta: &fs::Metadata, directory: bool) -> Result<InodeIdentity> {
    if if directory {
        !meta.is_dir()
    } else {
        !meta.is_file()
    } {
        bail!("shared copy requires real directories and regular files");
    }
    #[cfg(unix)]
    {
        if meta.mode() & 0o077 != 0 {
            bail!("shared copy staging must remain private");
        }
        Ok(InodeIdentity::of(meta))
    }
    #[cfg(not(unix))]
    {
        bail!("resumable shared copy requires a qualified Unix filesystem");
    }
}
struct Intent {
    bytes: u64,
    state: String,
    directory: Option<RecordedInode>,
    file: Option<RecordedInode>,
    bound_device: Option<u64>,
}
impl Intent {
    fn identities(&self) -> Result<(&RecordedInode, &RecordedInode)> {
        self.directory
            .as_ref()
            .zip(self.file.as_ref())
            .context("shared copy has no recorded staging identities")
    }

    fn bind_device(&mut self, parent: &Path) -> Result<()> {
        let (directory, file) = self.identities()?;
        let parent = open_read_only(parent)?;
        #[cfg(unix)]
        let device = {
            let metadata = parent.metadata()?;
            if !metadata.is_dir() {
                bail!("shared copy parent must remain a directory");
            }
            metadata.dev()
        };
        #[cfg(not(unix))]
        let device = 0;
        let same_recorded_device = directory.device == file.device;
        let valid_volume = match (&directory.durable, &file.durable) {
            (Some(directory), Some(file)) => {
                directory.volume == file.volume && volume_id(&parent) == Some(directory.volume)
            }
            (None, None) => device == directory.device,
            _ => false,
        };
        if !same_recorded_device || !valid_volume {
            bail!("shared copy filesystem identity changed");
        }
        // Keep the original receipt for the catalog's conditional updates.
        // The current device is valid only for this attempt.
        self.bound_device = Some(device);
        Ok(())
    }

    fn device(&self) -> Result<u64> {
        self.bound_device
            .context("shared copy filesystem was not checked")
    }

    fn ownership_params<'a>(&self, sha: &'a str) -> Result<(&'a str, i64, String, String)> {
        let (directory, file) = self.identities()?;
        Ok((
            sha,
            i64::try_from(self.bytes)?,
            serde_json::to_string(directory)?,
            serde_json::to_string(file)?,
        ))
    }
}
struct CopyPaths {
    dir: PathBuf,
    part: PathBuf,
    target: PathBuf,
}

fn private_directory(path: &Path) -> Result<()> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    builder.mode(0o700);
    builder.create(path)?;
    sync_parent(path)
}
fn verify_owned_file(meta: &fs::Metadata, intent: &Intent, expected_links: u64) -> Result<()> {
    let (_, file) = intent.identities()?;
    if !file.matches(meta, false, intent.device()?)? {
        bail!("shared copy output identity changed");
    }
    #[cfg(unix)]
    if meta.nlink() != expected_links {
        bail!("shared copy has unexpected hardlinks; preserve all copies");
    }
    Ok(())
}
fn source_witness(source: &Path, sha: &str, bytes: u64) -> crate::ManifestArtifact {
    crate::ManifestArtifact::from_sha256("SHARED_BLOB_SOURCE", source, sha.into(), bytes)
}

#[cfg(target_os = "macos")]
fn clone_download_prefix(
    source: &crate::ManifestArtifact,
    dir: &Path,
    part: &Path,
) -> Result<Option<(File, FileIdentity)>> {
    use crate::filesystem::{open_read_only, type_name};
    let path = Path::new(&source.path);
    let named = path.symlink_metadata()?;
    if !files::private_download(&named) || type_name(dir).as_deref() != Some("apfs") {
        return Ok(None);
    }
    let input = open_read_only(path)?;
    let identity = FileIdentity::of(&named).context("download clone has no source identity")?;
    let directory = File::open(dir)?;
    let Some(proof) = source
        .at_path(part)
        .clone_cached_checked(&input, path, &directory, part)?
    else {
        return Ok(None);
    };
    if FileIdentity::of(&input.metadata()?) != Some(identity)
        || FileIdentity::of(&path.symlink_metadata()?) != Some(identity)
    {
        return Err(crate::error::Condition::InputChanged
            .with_message("download changed while cloning its shared blob"));
    }
    Ok(Some((proof.remember_file()?, identity)))
}

fn create_prefix_file(
    _source: &crate::ManifestArtifact,
    _dir: &Path,
    part: &Path,
    _allow_reflink: bool,
) -> Result<(File, Option<FileIdentity>)> {
    #[cfg(target_os = "macos")]
    if _allow_reflink && let Some((file, identity)) = clone_download_prefix(_source, _dir, part)? {
        return Ok((file, Some(identity)));
    }
    let mut options = OpenOptions::new();
    options.read(true).write(true).create_new(true);
    #[cfg(unix)]
    options.mode(0o600).custom_flags(libc::O_NOFOLLOW);
    Ok((options.open(part)?, None))
}

impl SharedStore {
    fn copy_directory(&self, sha: &str) -> Result<PathBuf> {
        self.blob_path(sha)?;
        self.checked_path(&copy_relative(sha), false)
    }
    fn copy_intent(conn: &Connection, sha: &str) -> Result<Option<Intent>> {
        conn.query_optional_cached(
            "SELECT bytes,state,directory_identity_json,file_identity_json FROM blob_copies WHERE sha256=?1",
            [sha],
            |row| {
                let bytes = read_u64(row, 0)?;
                let state = catalog_text(row, 1, 16)?;
                let parse_identity = |column| {
                    optional_catalog_text(row, column, 256)?
                        .map(serde_json::from_str::<RecordedInode>)
                        .transpose()
                        .map_err(anyhow::Error::from)
                };
                let directory = parse_identity(2)?;
                let file = parse_identity(3)?;
                if !matches!(
                    (state, &directory, &file),
                    ("PREPARED", None, None) | ("WRITING" | "INSTALLED", Some(_), Some(_))
                ) {
                    bail!("shared copy ownership metadata is inconsistent");
                }
                Ok(Intent { bytes, state: state.to_owned(), directory, file, bound_device: None })
            },
        )
    }
    /// Even an unindexed staging directory holds collection. Absence or an
    /// unavailable/corrupt table never authorizes discarding possible data.
    pub(super) fn copy_pending(&self, connection: &Connection, sha: &str) -> Result<bool> {
        let indexed = Self::copy_intent(connection, sha)?.is_some();
        let dir = self.copy_directory(sha)?;
        Ok(indexed || dir.symlink_metadata().is_ok())
    }
    /// The temporary/final pair is the sole exception to the external-link
    /// refusal during an incoming retained-owner revival. Validate both exact
    /// recorded names/inodes and bytes; never infer ownership from nlink alone.
    pub(super) fn recoverable_copy_pair(
        &self,
        path: &Path,
        sha: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let Some(mut intent) = Self::copy_intent(&self.connection()?, sha)? else {
            return Ok(false);
        };
        if intent.state != "WRITING" || intent.bytes != bytes || path != self.blob_path(sha)? {
            return Ok(false);
        }
        let directory = self.copy_directory(sha)?;
        intent.bind_device(path.parent().context("shared blob has no parent")?)?;
        self.verify_copy_directory(&directory, &intent)?;
        let part = directory.join(COPY_PART);
        if !part.try_exists()? {
            return Ok(false);
        }
        self.verify_copy_pair(path, &part, sha, &intent, fence)?;
        Ok(true)
    }
    fn verify_copy_directory(&self, dir: &Path, intent: &Intent) -> Result<bool> {
        let metadata = match dir.symlink_metadata() {
            Ok(metadata) => metadata,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                if intent.state != "INSTALLED" {
                    bail!("owned shared copy directory disappeared");
                }
                return Ok(false);
            }
            Err(error) => return Err(error.into()),
        };
        let (directory, _) = intent.identities()?;
        if !directory.matches(&metadata, true, intent.device()?)? {
            bail!("shared copy directory identity changed");
        }
        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            if entry.file_name() != COPY_PART || !entry.file_type()?.is_file() {
                bail!("shared copy contains unexpected entries; preserve it");
            }
        }
        Ok(true)
    }
    fn open_verified_copy(
        &self,
        path: &Path,
        sha: &str,
        intent: &Intent,
        nlink: u64,
        fence: &Fence<'_>,
    ) -> Result<(File, fs::Metadata)> {
        verify_owned_file(&path.symlink_metadata()?, intent, nlink)?;
        let verified = self.open_verified_blob(path, sha, intent.bytes, fence)?;
        // Content equality cannot authorize a substituted inode. Recheck the
        // opened and named file after hashing, before installation or unlink.
        verify_owned_file(&verified.1, intent, nlink)?;
        verify_owned_file(&path.symlink_metadata()?, intent, nlink)?;
        Ok(verified)
    }

    fn verify_copy_pair(
        &self,
        target: &Path,
        part: &Path,
        sha: &str,
        intent: &Intent,
        fence: &Fence<'_>,
    ) -> Result<()> {
        // Both names must identify the recorded inode throughout verification.
        // Authenticate its bytes through the final name once.
        verify_owned_file(&part.symlink_metadata()?, intent, 2)?;
        self.open_verified_copy(target, sha, intent, 2, fence)?;
        verify_owned_file(&part.symlink_metadata()?, intent, 2)
    }
    /// Called only after the durable PREPARED owner and with the exclusive blob
    /// lock held. No capacity acquisition or project transaction occurs here.
    pub(super) fn publish_owned_copy(
        &self,
        source: &Path,
        sha: &str,
        bytes: u64,
        allow_reflink: bool,
        fence: &Fence<'_>,
    ) -> Result<Option<Reflink>> {
        fence.poll()?;
        if !source.metadata()?.is_file() {
            bail!("shared copy requires an authenticated regular source file");
        }
        let dir = self.copy_directory(sha)?;
        let target = self.blob_path(sha)?;
        // Staging is a private sibling of the target, on its actual filesystem.
        // A separately mounted blob shard must not turn installation into EXDEV.
        let parent = target.parent().context("shared blob has no parent")?;
        self.checked_path(parent.strip_prefix(&self.root)?, true)?;
        if target.symlink_metadata().is_ok() {
            // Existing global content cannot authorize a corrupt incoming
            // scientific source, even when no further payload copy is needed.
            if !source_witness(source, sha, bytes).matches_file_checked(fence)? {
                bail!("incoming source differs from its authenticated shared copy witness");
            }
        }
        let mut intent = match Self::copy_intent(&self.connection()?, sha)? {
            Some(intent) => intent,
            None => {
                if dir.symlink_metadata().is_ok() {
                    bail!("unindexed shared copy directory must be preserved");
                }
                if target.symlink_metadata().is_ok() {
                    self.verify_file_checked(&target, sha, bytes, fence)?;
                    return Ok(None);
                }
                fence.check_now()?;
                let inserted = self.connection()?.execute(
                    "INSERT INTO blob_copies(sha256,bytes,state) VALUES (?1,?2,'PREPARED')",
                    params![sha, i64::try_from(bytes)?],
                )?;
                if inserted != 1 {
                    bail!("shared copy intent was not recorded");
                }
                Intent {
                    bytes,
                    state: "PREPARED".into(),
                    directory: None,
                    file: None,
                    bound_device: None,
                }
            }
        };
        if intent.bytes != bytes {
            bail!("shared copy intent size differs from incoming source");
        }
        let paths = CopyPaths {
            part: dir.join(COPY_PART),
            dir,
            target,
        };
        let mut reflink_source = None;
        if intent.state == "PREPARED" {
            if paths.target.symlink_metadata().is_ok() {
                bail!("unowned shared copy target must be preserved");
            }
            (intent, reflink_source) = self.create_copy_prefix(
                &paths,
                &source_witness(source, sha, bytes),
                allow_reflink,
                fence,
            )?;
        } else {
            intent.bind_device(paths.target.parent().context("shared blob has no parent")?)?;
        }
        let has_dir = self.verify_copy_directory(&paths.dir, &intent)?;
        let has_part = paths.part.symlink_metadata().is_ok();
        if intent.state == "WRITING" {
            self.install_copy_prefix(source, &paths, sha, &intent, has_part, fence)?;
        } else if has_part {
            bail!("installed shared copy retains an unexpected prefix");
        }
        let verified = self.finish_copy(&paths, sha, &intent, has_dir, fence)?;
        Ok(reflink_source
            .zip(FileIdentity::of(&verified))
            .map(|(source, blob)| Reflink { source, blob }))
    }

    fn create_copy_prefix(
        &self,
        paths: &CopyPaths,
        source: &crate::ManifestArtifact,
        allow_reflink: bool,
        fence: &Fence<'_>,
    ) -> Result<(Intent, Option<FileIdentity>)> {
        let CopyPaths { dir, part, .. } = paths;
        fence.check_now()?;
        private_directory(dir).context("unrecorded shared staging exists; preserve it")?;
        let directory = private_named_identity(dir, true)?;
        let folder = open_read_only(dir)?;
        let folder_metadata = folder.metadata()?;
        if private_identity(&folder_metadata, true)? != directory {
            bail!("shared copy directory changed before creation");
        }
        let (staged, reflink_source) = create_prefix_file(source, dir, part, allow_reflink)?;
        let file_metadata = staged.metadata()?;
        let file = private_identity(&file_metadata, false)?;
        staged.sync_all()?;
        folder.sync_all()?;
        fence.poll()?;
        if directory.device != file.device
            || directory != private_named_identity(dir, true)?
            || file != private_named_identity(part, false)?
        {
            bail!("shared copy creation was substituted before ownership was recorded");
        }
        #[cfg(unix)]
        if staged.metadata()?.nlink() != 1 {
            bail!("new shared copy has unexpected hardlinks; preserve it");
        }
        let device = directory.device;
        let volume = volume_id(&folder);
        let mut directory = RecordedInode::capture(directory, &folder_metadata, volume);
        let mut file = RecordedInode::capture(file, &file_metadata, volume);
        if directory.durable.is_none() || file.durable.is_none() {
            directory.durable = None;
            file.durable = None;
        }
        let changed = self.connection()?.execute(
            "UPDATE blob_copies SET state='WRITING',directory_identity_json=?1,file_identity_json=?2
             WHERE sha256=?3 AND state='PREPARED' AND bytes=?4
             AND directory_identity_json IS NULL AND file_identity_json IS NULL",
            params![
                serde_json::to_string(&directory)?,
                serde_json::to_string(&file)?,
                source.checksum,
                i64::try_from(source.bytes)?,
            ],
        )?;
        if changed != 1 {
            bail!("shared copy intent changed before first byte");
        }
        fence.poll()?;
        Ok((
            Intent {
                bytes: source.bytes,
                state: "WRITING".into(),
                directory: Some(directory),
                file: Some(file),
                bound_device: Some(device),
            },
            reflink_source,
        ))
    }

    fn install_copy_prefix(
        &self,
        source: &Path,
        paths: &CopyPaths,
        sha: &str,
        intent: &Intent,
        has_part: bool,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let CopyPaths { dir, part, target } = paths;
        if target.symlink_metadata().is_ok() {
            if has_part {
                self.verify_copy_pair(target, part, sha, intent, fence)?;
            } else {
                // The temporary link is already gone. Preserve the recorded
                // inode and let finish_copy authenticate the sole final name.
                verify_owned_file(&target.symlink_metadata()?, intent, 1)?;
            }
        } else {
            if !has_part {
                bail!("owned shared copy prefix disappeared");
            }
            let (file, staged) = self.copy_verified_prefix(source, part, sha, intent, fence)?;
            fence.check_now()?;
            // Protect the private copy before authenticating its final name.
            // Installation changes file identity, so the final check must
            // follow both permission hardening and staging cleanup.
            files::protect_verified_blob(part, &file, &staged)?;
            let protected = file.metadata()?;
            let parent = target.parent().context("shared blob has no parent")?;
            fence.check_now()?;
            self.checked_path(parent.strip_prefix(&self.root)?, false)?;
            if !self.verify_copy_directory(dir, intent)? {
                bail!("owned shared copy directory disappeared before installation");
            }
            let staged = part.symlink_metadata()?;
            verify_owned_file(&staged, intent, 1)?;
            if !staged.permissions().readonly()
                || !rnaa_runtime::file_identity::same_observation(&protected, &staged)
            {
                return Err(crate::error::Condition::InputChanged
                    .with_message("shared copy prefix changed before installation"));
            }
            fs::hard_link(part, target)?;
            File::open(parent)?.sync_all()?;
            fence.poll()?;
            // Both names are checked before the temporary link is removed.
            // Finish authenticates the final bytes after those changes.
        }
        if has_part {
            fence.check_now()?;
            verify_owned_file(&part.symlink_metadata()?, intent, 2)?;
            verify_owned_file(&target.symlink_metadata()?, intent, 2)?;
            fs::remove_file(part)?;
            File::open(dir)?.sync_all()?;
        }
        fence.check_now()?;
        let ownership = intent.ownership_params(sha)?;
        let changed = self.connection()?.execute(
            "UPDATE blob_copies SET state='INSTALLED' WHERE sha256=?1 AND state='WRITING' AND bytes=?2
             AND directory_identity_json=?3 AND file_identity_json=?4",
            ownership,
        )?;
        if changed != 1 {
            bail!("shared copy ownership changed before installation completed");
        }
        fence.poll()
    }

    fn finish_copy(
        &self,
        paths: &CopyPaths,
        sha: &str,
        intent: &Intent,
        has_dir: bool,
        fence: &Fence<'_>,
    ) -> Result<fs::Metadata> {
        let CopyPaths { dir, target, .. } = paths;
        verify_owned_file(&target.symlink_metadata()?, intent, 1)?;
        if has_dir && self.verify_copy_directory(dir, intent)? {
            fence.check_now()?;
            fs::remove_dir(dir)?;
            sync_parent(dir)?;
        }
        // Authenticate both the bytes and the recorded inode after the last
        // filesystem change. A failure still leaves a recoverable intent.
        let (file, verified) = self.open_verified_copy(target, sha, intent, 1, fence)?;
        fence.check_now()?;
        files::protect_verified_blob(target, &file, &verified)?;
        verify_owned_file(&target.symlink_metadata()?, intent, 1)?;
        let ownership = intent.ownership_params(sha)?;
        let changed = self.connection()?.execute(
            "DELETE FROM blob_copies WHERE sha256=?1 AND state='INSTALLED' AND bytes=?2
             AND directory_identity_json=?3 AND file_identity_json=?4",
            ownership,
        )?;
        if changed != 1 {
            bail!("shared copy completion metadata changed");
        }
        fence.poll()?;
        Ok(verified)
    }

    fn copy_verified_prefix(
        &self,
        source: &Path,
        part: &Path,
        sha: &str,
        intent: &Intent,
        fence: &Fence<'_>,
    ) -> Result<(File, fs::Metadata)> {
        let named = part.symlink_metadata()?;
        verify_owned_file(&named, intent, 1)?;
        let witness = source_witness(source, sha, intent.bytes);
        if named.permissions().readonly() {
            // An interrupted installation can leave a complete protected
            // prefix. Reauthenticate both files before linking it.
            if !witness.matches_file_checked(fence)? {
                bail!("incoming source differs from its authenticated shared copy witness");
            }
            return self.open_verified_copy(part, sha, intent, 1, fence);
        }
        fence.poll()?;
        let mut options = OpenOptions::new();
        options.read(true).write(true);
        #[cfg(unix)]
        options.custom_flags(libc::O_NOFOLLOW);
        let mut output = options.open(part)?;
        let opened = output.metadata()?;
        // A pathname check cannot bind a later mutable open. Validate the
        // descriptor itself before the first read or write to its prefix.
        verify_owned_file(&opened, intent, 1)?;
        let length = opened.len();
        if length > intent.bytes {
            bail!("shared copy prefix exceeds authenticated source");
        }
        fence.poll()?;
        let mut input = witness.reader_checked(fence)?;
        let mut expected = [0u8; 64 * 1024];
        let mut prefix = [0u8; 64 * 1024];
        let mut offset = 0u64;
        loop {
            let n = input.read(&mut expected)?;
            if n == 0 {
                break;
            }
            let retained = length.saturating_sub(offset).min(n as u64) as usize;
            if retained > 0 {
                output.read_exact(&mut prefix[..retained])?;
                if prefix[..retained] != expected[..retained] {
                    bail!(
                        "interrupted shared copy prefix differs from authenticated source; preserve it"
                    );
                }
            }
            output.write_all(&expected[retained..n])?;
            offset = offset
                .checked_add(n as u64)
                .context("shared copy size overflow")?;
        }
        input.finish()?;
        output.sync_all()?;
        sync_parent(part)?;
        let written = output.metadata()?;
        verify_owned_file(&written, intent, 1)?;
        if written.len() != offset || offset != intent.bytes {
            bail!("shared copy length differs from its authenticated source");
        }
        // The same descriptor compared the retained prefix and wrote the
        // remainder from the verified source stream. The copy intent stays
        // live until finish_copy authenticates the installed bytes.
        Ok((output, written))
    }
}

#[cfg(test)]
mod tests;
