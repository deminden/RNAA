//! Durable ownership of private copy prefixes under the exclusive blob lock.
//! Any authenticated identical source can resume; unknown data is never adopted.
use super::*;
use serde::{Deserialize, Serialize};
#[cfg(unix)]
use std::os::unix::fs::{DirBuilderExt, MetadataExt, OpenOptionsExt};
use std::{
    fs::OpenOptions,
    io::{Read, Write},
};

#[derive(Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Identity {
    device: u64,
    inode: u64,
}
impl Identity {
    fn capture(path: &Path, directory: bool) -> Result<Self> {
        let meta = path.symlink_metadata()?;
        Self::from_metadata(&meta, directory)
    }
    fn from_metadata(meta: &fs::Metadata, directory: bool) -> Result<Self> {
        if meta.file_type().is_symlink()
            || if directory {
                !meta.is_dir()
            } else {
                !meta.is_file()
            }
        {
            bail!("shared copy requires real directories and regular files");
        }
        #[cfg(unix)]
        {
            if meta.mode() & 0o077 != 0 {
                bail!("shared copy staging must remain private");
            }
            Ok(Self {
                device: meta.dev(),
                inode: meta.ino(),
            })
        }
        #[cfg(not(unix))]
        {
            bail!("resumable shared copy requires a qualified Unix filesystem");
        }
    }
}
struct Intent {
    bytes: u64,
    state: String,
    directory: Option<Identity>,
    file: Option<Identity>,
}
fn cell(row: &rusqlite::Row<'_>, column: usize, max: usize) -> rusqlite::Result<String> {
    let text = row
        .get_ref(column)?
        .as_str()
        .map_err(|_| rusqlite::Error::InvalidQuery)?;
    if text.len() > max {
        return Err(rusqlite::Error::FromSqlConversionFailure(
            column,
            rusqlite::types::Type::Text,
            std::io::Error::other("shared copy metadata exceeds its bounded envelope").into(),
        ));
    }
    Ok(text.into())
}
fn identity_cell(row: &rusqlite::Row<'_>, column: usize) -> rusqlite::Result<Option<String>> {
    match row.get_ref(column)? {
        rusqlite::types::ValueRef::Null => Ok(None),
        _ => cell(row, column, 256).map(Some),
    }
}
fn private_directory(path: &Path) -> Result<()> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    builder.mode(0o700);
    builder.create(path)?;
    File::open(path.parent().context("shared copy has no parent")?)?.sync_all()?;
    Ok(())
}
fn verify_owned_file(meta: &fs::Metadata, intent: &Intent, expected_links: u64) -> Result<()> {
    if Some(Identity::from_metadata(meta, false)?) != intent.file {
        bail!("shared copy output identity changed");
    }
    #[cfg(unix)]
    if meta.nlink() != expected_links {
        bail!("shared copy has unexpected hardlinks; preserve all copies");
    }
    Ok(())
}
fn source_witness(source: &Path, sha: &str, bytes: u64) -> crate::ManifestArtifact {
    crate::ManifestArtifact {
        kind: "SHARED_BLOB_SOURCE".into(),
        path: source.display().to_string(),
        checksum_type: "sha256".into(),
        checksum: sha.into(),
        bytes,
    }
}
impl SharedStore {
    fn copy_directory(&self, sha: &str) -> Result<PathBuf> {
        let blob = self.blob_path(sha)?;
        let directory = blob
            .parent()
            .context("shared blob parent missing")?
            .join(format!(".copy-{sha}"));
        self.checked_path(directory.strip_prefix(&self.root)?, false)
    }
    fn copy_intent(&self, sha: &str) -> Result<Option<Intent>> {
        let row = self.connection()?.query_row(
            "SELECT bytes,state,directory_identity_json,file_identity_json FROM blob_copies WHERE sha256=?1",
            [sha], |row| Ok((read_u64(row,0)?,cell(row,1,16)?,identity_cell(row,2)?,identity_cell(row,3)?)),
        ).optional()?;
        let Some((bytes, state, directory, file)) = row else {
            return Ok(None);
        };
        let directory = directory.map(|s| serde_json::from_str(&s)).transpose()?;
        let file = file.map(|s| serde_json::from_str(&s)).transpose()?;
        if !matches!(
            (state.as_str(), &directory, &file),
            ("PREPARED", None, None) | ("WRITING" | "INSTALLED", Some(_), Some(_))
        ) {
            bail!("shared copy ownership metadata is inconsistent");
        }
        Ok(Some(Intent {
            bytes,
            state,
            directory,
            file,
        }))
    }
    /// Even an unindexed staging directory holds collection. Absence or an
    /// unavailable/corrupt table never authorizes discarding possible data.
    pub(super) fn copy_pending(&self, sha: &str) -> Result<bool> {
        let indexed = self.copy_intent(sha)?.is_some();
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
        check: &dyn Fn() -> Result<()>,
    ) -> Result<bool> {
        let Some(intent) = self.copy_intent(sha)? else {
            return Ok(false);
        };
        if intent.state != "WRITING" || intent.bytes != bytes || path != self.blob_path(sha)? {
            return Ok(false);
        }
        let directory = self.copy_directory(sha)?;
        self.verify_copy_directory(&directory, &intent)?;
        let part = directory.join("values.part");
        if !part.try_exists()? {
            return Ok(false);
        }
        self.verify_copy_file(path, sha, &intent, 2, check)?;
        self.verify_copy_file(&part, sha, &intent, 2, check)?;
        Ok(true)
    }
    fn verify_copy_directory(&self, dir: &Path, intent: &Intent) -> Result<bool> {
        if dir
            .symlink_metadata()
            .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
        {
            if intent.state != "INSTALLED" {
                bail!("owned shared copy directory disappeared");
            }
            return Ok(false);
        }
        if Some(Identity::capture(dir, true)?) != intent.directory {
            bail!("shared copy directory identity changed");
        }
        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            if entry.file_name() != "values.part" || !entry.file_type()?.is_file() {
                bail!("shared copy contains unexpected entries; preserve it");
            }
        }
        Ok(true)
    }
    fn verify_copy_file(
        &self,
        path: &Path,
        sha: &str,
        intent: &Intent,
        nlink: u64,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        verify_owned_file(&path.symlink_metadata()?, intent, nlink)?;
        self.verify_file_checked(path, sha, intent.bytes, check)?;
        // Content equality cannot authorize a substituted inode. Recheck the
        // named file after hashing, before any installation or unlink.
        verify_owned_file(&path.symlink_metadata()?, intent, nlink)
    }
    /// Called only after the durable PREPARED owner and with the exclusive blob
    /// lock held. No capacity acquisition or project transaction occurs here.
    pub(super) fn publish_owned_copy(
        &self,
        source: &Path,
        sha: &str,
        bytes: u64,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        check()?;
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
            let mut checks = 0u64;
            let valid = source_witness(source, sha, bytes).matches_file_checked(|| {
                if checks.is_multiple_of(16) {
                    check()?;
                }
                checks += 1;
                Ok(())
            })?;
            if !valid {
                bail!("incoming source differs from its authenticated shared copy witness");
            }
            check()?;
        }
        let mut intent = self.copy_intent(sha)?;
        if intent.is_none() {
            if dir.symlink_metadata().is_ok() {
                bail!("unindexed shared copy directory must be preserved");
            }
            if target.symlink_metadata().is_ok() {
                return self.verify_file_checked(&target, sha, bytes, check);
            }
            self.connection()?.execute(
                "INSERT INTO blob_copies(sha256,bytes,state) VALUES (?1,?2,'PREPARED')",
                params![sha, i64::try_from(bytes)?],
            )?;
            check()?;
            intent = self.copy_intent(sha)?;
        }
        let mut intent = intent.context("shared copy intent disappeared")?;
        if intent.bytes != bytes {
            bail!("shared copy intent size differs from incoming source");
        }
        let part = dir.join("values.part");
        if intent.state == "PREPARED" {
            if target.symlink_metadata().is_ok() {
                bail!("unowned shared copy target must be preserved");
            }
            private_directory(&dir).context("unrecorded shared staging exists; preserve it")?;
            let directory = Identity::capture(&dir, true)?;
            let mut options = OpenOptions::new();
            options.read(true).write(true).create_new(true);
            #[cfg(unix)]
            options.mode(0o600).custom_flags(libc::O_NOFOLLOW);
            let staged = options.open(&part)?;
            let file = Identity::from_metadata(&staged.metadata()?, false)?;
            staged.sync_all()?;
            File::open(&dir)?.sync_all()?;
            check()?;
            if directory != Identity::capture(&dir, true)?
                || file != Identity::capture(&part, false)?
            {
                bail!("shared copy creation was substituted before ownership was recorded");
            }
            #[cfg(unix)]
            if staged.metadata()?.nlink() != 1 {
                bail!("new shared copy has unexpected hardlinks; preserve it");
            }
            let changed=self.connection()?.execute(
                "UPDATE blob_copies SET state='WRITING',directory_identity_json=?1,file_identity_json=?2 WHERE sha256=?3 AND state='PREPARED' AND bytes=?4 AND directory_identity_json IS NULL AND file_identity_json IS NULL",
                params![serde_json::to_string(&directory)?,serde_json::to_string(&file)?,sha,i64::try_from(bytes)?])?;
            if changed != 1 {
                bail!("shared copy intent changed before first byte");
            }
            intent = self
                .copy_intent(sha)?
                .context("shared copy intent disappeared")?;
            check()?;
        }
        let has_dir = self.verify_copy_directory(&dir, &intent)?;
        let has_part = part.symlink_metadata().is_ok();
        if intent.state == "WRITING" {
            if target.symlink_metadata().is_ok() {
                self.verify_copy_file(&target, sha, &intent, if has_part { 2 } else { 1 }, check)?;
                if has_part {
                    self.verify_copy_file(&part, sha, &intent, 2, check)?;
                }
            } else {
                if !has_part {
                    bail!("owned shared copy prefix disappeared");
                }
                self.copy_verified_prefix(source, &part, sha, &intent, check)?;
                let parent = target.parent().context("shared blob has no parent")?;
                self.checked_path(parent.strip_prefix(&self.root)?, true)?;
                fs::hard_link(&part, &target)?;
                File::open(parent)?.sync_all()?;
                check()?;
                self.verify_copy_file(&target, sha, &intent, 2, check)?;
                self.verify_copy_file(&part, sha, &intent, 2, check)?;
            }
            if has_part {
                fs::remove_file(&part)?;
                File::open(&dir)?.sync_all()?;
            }
            check()?;
            if self.connection()?.execute("UPDATE blob_copies SET state='INSTALLED' WHERE sha256=?1 AND state='WRITING' AND bytes=?2 AND directory_identity_json=?3 AND file_identity_json=?4",
                params![sha,i64::try_from(bytes)?,serde_json::to_string(intent.directory.as_ref().unwrap())?,serde_json::to_string(intent.file.as_ref().unwrap())?])? != 1 {
                bail!("shared copy ownership changed before installation completed");
            }
            check()?;
        } else if has_part {
            bail!("installed shared copy retains an unexpected prefix");
        }
        self.verify_copy_file(&target, sha, &intent, 1, check)?;
        if has_dir {
            fs::remove_dir(&dir)?;
            File::open(dir.parent().unwrap())?.sync_all()?;
        }
        check()?;
        if self.connection()?.execute("DELETE FROM blob_copies WHERE sha256=?1 AND state='INSTALLED' AND bytes=?2 AND directory_identity_json=?3 AND file_identity_json=?4",
            params![sha,i64::try_from(bytes)?,serde_json::to_string(intent.directory.as_ref().unwrap())?,serde_json::to_string(intent.file.as_ref().unwrap())?])? != 1 {
            bail!("shared copy completion metadata changed");
        }
        check()
    }
    fn copy_verified_prefix(
        &self,
        source: &Path,
        part: &Path,
        sha: &str,
        intent: &Intent,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        verify_owned_file(&part.symlink_metadata()?, intent, 1)?;
        check()?;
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
        let witness = source_witness(source, sha, intent.bytes);
        let mut checks = 0u64;
        let mut input = witness.reader_checked(|| {
            if checks.is_multiple_of(16) {
                check()?;
            }
            checks += 1;
            Ok(())
        })?;
        let mut expected = [0u8; 64 * 1024];
        let mut prefix = [0u8; 64 * 1024];
        let mut offset = 0u64;
        let mut chunks = 0u64;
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
            chunks += 1;
            // Keep the first copied-prefix boundary observable. The reader
            // checks cancellation at least once per MiB thereafter.
            if chunks == 1 {
                check()?;
            }
            offset = offset
                .checked_add(n as u64)
                .context("shared copy size overflow")?;
        }
        input.finish()?;
        check()?;
        if offset != intent.bytes {
            bail!("shared copy consumed length changed");
        }
        output.sync_all()?;
        File::open(part.parent().unwrap())?.sync_all()?;
        self.verify_copy_file(part, sha, intent, 1, check)
    }
}

#[cfg(test)]
mod tests;
