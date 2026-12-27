//! Settings for the reads of SRA archives.
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Deserializer, Serialize, de::IgnoredAny};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ExtractionConfig {
    /// Zero derives the size from the archive and free disk space.
    pub max_output_bytes: u64,
    /// Fetch, check and record the reference sequences that archives of aligned
    /// reads need.
    pub fetch_references: bool,
    /// Where fetched sequences stay for later runs. Empty uses
    /// `$HOME/.cache/rnaa/refseq/v1`.
    pub reference_cache: String,
    /// What to do with spots that lack a read of the declared layout.
    pub incomplete_spots: IncompleteSpots,
    /// What to do with a run whose declared layout does not fit its reads.
    pub layout_mismatch: LayoutPolicy,
    pub max_line_bytes: u64,
    pub timeout_seconds: u64,
    // Settings of the xsra program, which RNAA 0.9 and earlier used.
    #[doc(hidden)]
    #[serde(skip_serializing)]
    pub executable: Retired,
    #[doc(hidden)]
    #[serde(skip_serializing)]
    pub child_memory_bytes: Retired,
    #[doc(hidden)]
    #[serde(skip_serializing)]
    pub allow_remote_references: Retired,
}

/// A setting that is read and has no effect.
#[doc(hidden)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Retired;

impl<'de> Deserialize<'de> for Retired {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        IgnoredAny::deserialize(deserializer).map(|_| Self)
    }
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

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum LayoutPolicy {
    /// Refuse the run and say what its reads look like.
    #[default]
    Fail,
    /// Use PAIRED or SINGLE as the reads show. Joined mates are refused.
    Archive,
    /// Also pair joined mates by their order.
    #[serde(rename = "archive+joined")]
    #[value(name = "archive+joined")]
    ArchiveAndJoined,
}

impl LayoutPolicy {
    /// Whether a run may get this layout from its reads.
    pub fn allows(self, layout: crate::LibraryLayout) -> bool {
        use crate::LibraryLayout::{Paired, PairedJoined, Single};
        match self {
            Self::Fail => false,
            Self::Archive => matches!(layout, Single | Paired),
            Self::ArchiveAndJoined => matches!(layout, Single | Paired | PairedJoined),
        }
    }
}

impl Default for ExtractionConfig {
    fn default() -> Self {
        Self {
            max_output_bytes: 0,
            fetch_references: true,
            reference_cache: String::new(),
            incomplete_spots: IncompleteSpots::default(),
            layout_mismatch: LayoutPolicy::default(),
            max_line_bytes: 1024 * 1024,
            timeout_seconds: 86400,
            executable: Retired,
            child_memory_bytes: Retired,
            allow_remote_references: Retired,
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
        if self.reference_cache.contains('\0') {
            bail!("extract.reference_cache must be a path without NUL bytes");
        }
        if self.max_line_bytes == 0 || self.timeout_seconds == 0 {
            bail!("extraction line and timeout limits must be positive");
        }
        usize::try_from(self.max_line_bytes)
            .context("extract.max_line_bytes does not fit this platform")?;
        self.max_line_bytes
            .checked_mul(16)
            .context("extract.max_line_bytes is too large")?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn old_settings_are_accepted_and_impossible_limits_are_refused() -> Result<()> {
        ExtractionConfig::default().validate()?;
        let legacy: crate::ProjectConfig = serde_json::from_value(
            serde_json::json!({"project":{"name":"legacy","schema_version":1}}),
        )?;
        assert_eq!(legacy.extract, ExtractionConfig::default());
        let xsra: ExtractionConfig = toml::from_str(
            "executable = \"xsra\"\nchild_memory_bytes = 1\nallow_remote_references = true\n",
        )?;
        assert_eq!(xsra, ExtractionConfig::default());
        assert!(!toml::to_string(&xsra)?.contains("executable"));
        assert!(toml::from_str::<ExtractionConfig>("executabel = 1").is_err());
        for (field, value) in [
            ("max_line_bytes", 0),
            ("max_line_bytes", u64::MAX),
            ("timeout_seconds", 0),
        ] {
            let mut config = serde_json::to_value(ExtractionConfig::default())?;
            config[field] = value.into();
            let config = serde_json::from_value::<ExtractionConfig>(config)?;
            assert!(config.validate().is_err(), "{field} = {value}");
        }
        Ok(())
    }
}
