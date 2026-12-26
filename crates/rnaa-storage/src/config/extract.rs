//! Optional extraction policy. Validation never requires installation.
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ExtractionConfig {
    pub executable: String,
    /// Zero derives the size from the archive and free disk space.
    pub max_output_bytes: u64,
    pub child_memory_bytes: u64,
    /// Fetch, check and record the reference sequences that archives of aligned
    /// reads need.
    pub fetch_references: bool,
    /// Where fetched sequences stay for later runs. Empty uses
    /// `$HOME/.cache/rnaa/refseq/v1`.
    pub reference_cache: String,
    /// Projects of RNAA 0.8.1 and earlier could let the decoder fetch the
    /// sequences. This was part of an extraction's identity, so it is kept there.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub allow_remote_references: bool,
    /// What to do with spots that lack a read of the declared layout.
    pub incomplete_spots: IncompleteSpots,
    pub max_line_bytes: u64,
    pub timeout_seconds: u64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum IncompleteSpots {
    /// Use the FASTQ files from ENA if they fit, otherwise fail.
    #[default]
    Fail,
    /// Leave such spots out and record how many there were.
    Skip,
}

impl Default for ExtractionConfig {
    fn default() -> Self {
        Self {
            executable: "xsra".into(),
            max_output_bytes: 0,
            child_memory_bytes: 1024 * 1024 * 1024,
            fetch_references: true,
            reference_cache: String::new(),
            allow_remote_references: false,
            incomplete_spots: IncompleteSpots::default(),
            max_line_bytes: 1024 * 1024,
            timeout_seconds: 86400,
        }
    }
}
impl ExtractionConfig {
    /// `None` when the default is used and `HOME` is not set.
    pub fn reference_cache_path(&self) -> Option<std::path::PathBuf> {
        if !self.reference_cache.is_empty() {
            return Some((&self.reference_cache).into());
        }
        let home = std::path::PathBuf::from(std::env::var_os("HOME")?);
        Some(home.join(".cache/rnaa/refseq/v1"))
    }

    pub fn validate(&self) -> Result<()> {
        if self.executable.trim().is_empty() || self.executable.contains('\0') {
            bail!("extract.executable must be a nonempty tool name or path without NUL bytes");
        }
        if self.reference_cache.contains('\0') {
            bail!("extract.reference_cache must be a path without NUL bytes");
        }
        if self.child_memory_bytes == 0 || self.max_line_bytes == 0 || self.timeout_seconds == 0 {
            bail!("extraction memory, line and timeout limits must be positive");
        }
        usize::try_from(self.max_line_bytes)
            .context("extract.max_line_bytes does not fit this platform")?;
        self.max_line_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .and_then(|n| n.checked_add(self.child_memory_bytes))
            .and_then(|n| n.checked_add(crate::subprocess::GUARDIAN_MEMORY_BYTES))
            .context("extractor memory allowance overflows")?;
        self.timeout_seconds
            .checked_mul(1000)
            .context("extract.timeout_seconds overflows guardian timing")?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn optional_tool_policy_defaults_without_installation_but_refuses_invalid_limits() -> Result<()>
    {
        ExtractionConfig::default().validate()?;
        let legacy: crate::ProjectConfig = serde_json::from_value(
            serde_json::json!({"project":{"name":"legacy","schema_version":1}}),
        )?;
        assert_eq!(legacy.extract, ExtractionConfig::default());
        for field in ["child_memory_bytes", "max_line_bytes", "timeout_seconds"] {
            let mut value = serde_json::to_value(ExtractionConfig::default())?;
            value[field] = 0.into();
            assert!(
                serde_json::from_value::<ExtractionConfig>(value)?
                    .validate()
                    .is_err()
            );
        }
        for field in ["child_memory_bytes", "max_line_bytes", "timeout_seconds"] {
            let mut value = serde_json::to_value(ExtractionConfig::default())?;
            value[field] = u64::MAX.into();
            assert!(
                serde_json::from_value::<ExtractionConfig>(value)?
                    .validate()
                    .is_err()
            );
        }
        Ok(())
    }
}
