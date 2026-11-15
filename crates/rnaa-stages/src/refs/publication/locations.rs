//! Capture existing directory authority before capacity or blob waits.
use anyhow::{Context, Result, bail};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Location {
    requested: PathBuf,
    normalized: PathBuf,
    anchor: PathBuf,
    identity: Identity,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(super) struct Identity {
    device: u64,
    inode: u64,
}
impl Identity {
    pub fn capture(path: &Path, directory: bool) -> Result<Self> {
        let m = path.symlink_metadata()?;
        if m.file_type().is_symlink() || if directory { !m.is_dir() } else { !m.is_file() } {
            bail!("reference publication path changed type");
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if !directory && m.nlink() != 1 {
                bail!("reference publication has foreign hardlinks");
            }
            Ok(Self {
                device: m.dev(),
                inode: m.ino(),
            })
        }
        #[cfg(not(unix))]
        {
            bail!("reference views require a qualified Unix filesystem")
        }
    }
}
fn normalize(path: &Path) -> Result<(PathBuf, PathBuf)> {
    let mut parent = path;
    let mut missing = Vec::new();
    loop {
        match fs::canonicalize(parent) {
            Ok(anchor) => {
                let mut normalized = anchor.clone();
                for name in missing.into_iter().rev() {
                    normalized.push(name);
                }
                return Ok((normalized, anchor));
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                let name = parent
                    .file_name()
                    .context("reference destination has no existing ancestor")?;
                missing.push(name.to_owned());
                parent = parent
                    .parent()
                    .context("reference destination parent missing")?;
            }
            Err(e) => return Err(e.into()),
        }
    }
}
impl Location {
    pub fn capture(path: &Path) -> Result<Self> {
        let (normalized, anchor) = normalize(path)?;
        let identity = Identity::capture(&anchor, true)?;
        Ok(Self {
            requested: path.into(),
            normalized,
            anchor,
            identity,
        })
    }
    pub fn validate(&self) -> Result<()> {
        if normalize(&self.requested)?.0 != self.normalized
            || Identity::capture(&self.anchor, true)? != self.identity
        {
            bail!("reference publication destination changed during admission");
        }
        Ok(())
    }
    pub fn path(&self) -> &Path {
        &self.normalized
    }
}
