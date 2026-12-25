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
    /// Let the decoder fetch the reference sequences of aligned archives.
    pub allow_remote_references: bool,
    pub max_line_bytes: u64,
    pub timeout_seconds: u64,
}
impl Default for ExtractionConfig {
    fn default() -> Self {
        Self {
            executable: "xsra".into(),
            max_output_bytes: 0,
            child_memory_bytes: 1024 * 1024 * 1024,
            allow_remote_references: false,
            max_line_bytes: 1024 * 1024,
            timeout_seconds: 86400,
        }
    }
}
impl ExtractionConfig {
    pub fn validate(&self) -> Result<()> {
        if self.executable.trim().is_empty() || self.executable.contains('\0') {
            bail!("extract.executable must be a nonempty tool name or path without NUL bytes");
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
