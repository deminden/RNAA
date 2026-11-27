//! Capture existing directory authority before capacity or blob waits.
use anyhow::{Result, bail};
use rnaa_runtime::{FenceProbe, ProbeThrottle, throttle::DEFAULT_PROBE_INTERVAL};
use rnaa_storage::{Fence, error::Condition, filesystem::canonical_destination};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Location {
    requested: PathBuf,
    normalized: PathBuf,
    anchor: PathBuf,
    identity: Identity,
}

/// Check directory identity independently of throttled catalog probes.
pub(crate) struct PublicationAuthority<'a> {
    pub(crate) fence: &'a Fence<'a>,
    pub(crate) locations: &'a [&'a Location],
}
impl PublicationAuthority<'_> {
    pub(super) fn validate_locations(&self) -> Result<()> {
        for location in self.locations {
            location.validate()?;
        }
        Ok(())
    }
    pub(super) fn poll(&self) -> Result<()> {
        self.fence.poll()?;
        self.validate_locations()
    }

    /// Validate paths during long reads and again before accepting the result.
    pub(super) fn with_read_fence<T>(
        &self,
        read: impl FnOnce(&Fence<'_>) -> Result<T>,
    ) -> Result<T> {
        let probe = LocationProbe {
            authority: self,
            throttle: ProbeThrottle::new(DEFAULT_PROBE_INTERVAL),
        };
        let locations = Fence::for_probe(&probe);
        let fence = Fence::join(self.fence, &locations);
        let result = read(&fence)?;
        self.validate_locations()?;
        Ok(result)
    }
}

struct LocationProbe<'a> {
    authority: &'a PublicationAuthority<'a>,
    throttle: ProbeThrottle,
}

impl FenceProbe for LocationProbe<'_> {
    fn probe(&self, force: bool) -> Result<()> {
        let validate = || self.authority.validate_locations();
        if force {
            self.throttle.check_now(validate)
        } else {
            self.throttle.check(validate)
        }
    }

    fn has_current_success(&self) -> bool {
        self.throttle.has_current_success()
    }
}

pub(crate) use rnaa_runtime::file_identity::InodeIdentity as Identity;

pub(super) fn identity(path: &Path, directory: bool) -> Result<Identity> {
    let metadata = path.symlink_metadata()?;
    if if directory {
        !metadata.is_dir()
    } else {
        !metadata.is_file()
    } {
        bail!("payload publication path changed type");
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if !directory && metadata.nlink() != 1 {
            bail!("payload publication has foreign hardlinks");
        }
        Ok(Identity::of(&metadata))
    }
    #[cfg(not(unix))]
    {
        bail!("payload views require a qualified Unix filesystem");
    }
}
impl Location {
    pub fn capture(path: &Path) -> Result<Self> {
        let (normalized, anchor) = canonical_destination(path)?;
        let identity = identity(&anchor, true)?;
        Ok(Self {
            requested: path.into(),
            normalized,
            anchor,
            identity,
        })
    }
    pub fn validate(&self) -> Result<()> {
        if canonical_destination(&self.requested)?.0 != self.normalized
            || identity(&self.anchor, true)? != self.identity
        {
            return Err(Condition::InputChanged
                .with_message("payload publication destination changed during admission"));
        }
        Ok(())
    }
    pub fn path(&self) -> &Path {
        &self.normalized
    }
}
