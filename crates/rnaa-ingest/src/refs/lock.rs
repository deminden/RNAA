//! Pin what `refs.ensembl = "latest"` resolved to, and fail closed when it
//! later resolves differently (owner decision: reference release pinning).
//!
//! The pin lives in the machine-owned `rnaa.lock.toml` beside `rnaa.toml`.
//! Explicit releases and custom references are reproducible on their own and
//! are never pinned.
use anyhow::{Context, Result};
use rnaa_storage::error::{Condition, tag};
use serde::{Deserialize, Serialize};
use std::{fs, io::Write, path::Path};

pub(super) const LOCK_FILE: &str = "rnaa.lock.toml";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct ReferencePin {
    pub provider: String,
    pub organism: String,
    pub release: String,
    pub pinned_at: String,
}

#[derive(Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct LockFile {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    reference: Option<ReferencePin>,
}

/// What the configuration asked for, as far as pinning is concerned.
pub(super) struct Resolution<'a> {
    pub requested_latest: bool,
    pub provider: &'a str,
    pub organism: &'a str,
    pub release: &'a str,
}

/// Record the first resolution of `latest`; refuse a different one later.
/// Returns the pin in force, if any.
pub(super) fn check_or_pin(root: &Path, resolved: &Resolution<'_>) -> Result<Option<ReferencePin>> {
    if !resolved.requested_latest || resolved.provider == "custom" {
        return Ok(None);
    }
    let path = root.join(LOCK_FILE);
    let mut lock = read(&path)?;
    if let Some(pin) = &lock.reference {
        if pin.provider == resolved.provider
            && pin.organism == resolved.organism
            && pin.release == resolved.release
        {
            return Ok(Some(pin.clone()));
        }
        return Err(Condition::InputChanged.with_message(format_args!(
            "refs.ensembl = \"latest\" now resolves to {} {} {}, but this project is \
             pinned to {} {} {} in {LOCK_FILE}. To keep the pinned reference set \
             refs.ensembl = \"{}\" in rnaa.toml; to move to the new release delete \
             the [reference] table from {LOCK_FILE} (results built on the old \
             reference stay as they are)",
            resolved.provider,
            resolved.organism,
            resolved.release,
            pin.provider,
            pin.organism,
            pin.release,
            pin.release,
        )));
    }
    let pin = ReferencePin {
        provider: resolved.provider.into(),
        organism: resolved.organism.into(),
        release: resolved.release.into(),
        pinned_at: rnaa_storage::util::now_rfc3339(),
    };
    lock.reference = Some(pin.clone());
    write(&path, &lock)?;
    tracing::info!(
        release = %pin.release,
        "pinned refs.ensembl = \"latest\" to this release in {LOCK_FILE}"
    );
    Ok(Some(pin))
}

fn read(path: &Path) -> Result<LockFile> {
    match fs::read_to_string(path) {
        Ok(text) => toml::from_str(&text)
            .with_context(|| format!("invalid {}", path.display()))
            .map_err(|error| tag(error, Condition::InvalidConfiguration)),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(LockFile::default()),
        Err(error) => Err(error).with_context(|| format!("failed to read {}", path.display())),
    }
}

fn write(path: &Path, lock: &LockFile) -> Result<()> {
    rnaa_storage::util::publish_file(
        path,
        |staged| {
            let mut file = fs::File::create(staged)?;
            file.write_all(
                b"# Machine-owned by RNAA: records what refs.ensembl = \"latest\" resolved to.\n\
              # Delete the [reference] table to re-pin on the next refs prepare.\n\n",
            )?;
            file.write_all(toml::to_string(lock)?.as_bytes())?;
            Ok(())
        },
        &rnaa_storage::Fence::never(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::condition;

    fn latest(release: &str) -> Resolution<'_> {
        Resolution {
            requested_latest: true,
            provider: "gencode",
            organism: "human",
            release,
        }
    }

    #[test]
    fn first_latest_resolution_is_pinned_and_a_different_one_fails_closed() -> Result<()> {
        let root = tempfile::tempdir()?;
        let pin = check_or_pin(root.path(), &latest("v48"))?.context("pin missing")?;
        assert_eq!(pin.release, "v48");
        let text = fs::read_to_string(root.path().join(LOCK_FILE))?;
        assert!(text.starts_with("# Machine-owned"));
        // The same resolution passes and keeps the original pin time.
        let again = check_or_pin(root.path(), &latest("v48"))?.context("pin missing")?;
        assert_eq!(again, pin);
        let error = check_or_pin(root.path(), &latest("v49")).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert_eq!(read(&root.path().join(LOCK_FILE))?.reference, Some(pin));
        // Re-pinning is deleting the table.
        fs::write(root.path().join(LOCK_FILE), "")?;
        let repinned = check_or_pin(root.path(), &latest("v49"))?.context("pin missing")?;
        assert_eq!(repinned.release, "v49");
        Ok(())
    }

    #[test]
    fn explicit_and_custom_references_are_not_pinned() -> Result<()> {
        let root = tempfile::tempdir()?;
        let explicit = Resolution {
            requested_latest: false,
            ..latest("v48")
        };
        assert!(check_or_pin(root.path(), &explicit)?.is_none());
        let custom = Resolution {
            provider: "custom",
            ..latest("custom")
        };
        assert!(check_or_pin(root.path(), &custom)?.is_none());
        assert!(!root.path().join(LOCK_FILE).exists());
        Ok(())
    }

    #[test]
    fn a_damaged_lock_file_is_an_error_not_a_silent_repin() -> Result<()> {
        let root = tempfile::tempdir()?;
        fs::write(root.path().join(LOCK_FILE), "[reference]\nrelease = 3\n")?;
        let error = check_or_pin(root.path(), &latest("v48")).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidConfiguration));
        Ok(())
    }
}
