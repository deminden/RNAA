//! Declared categorical contrast identity.
use rnaa_runtime::{Fence, error::Condition};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContrastSpec {
    pub name: String,
    pub factor: String,
    pub level_a: String,
    pub level_b: String,
}

impl ContrastSpec {
    pub fn new(name: Option<String>, factor: String, level_a: String, level_b: String) -> Self {
        let auto_name =
            rnaa_runtime::sanitize_basename(&format!("{factor}_{level_a}_vs_{level_b}"));
        Self {
            name: name.unwrap_or(auto_name),
            factor,
            level_a,
            level_b,
        }
    }

    /// Validate properties of the requested contrasts that need no fitted model.
    pub fn validate_all(definitions: &[Self], fence: &Fence<'_>) -> anyhow::Result<()> {
        let mut names = BTreeSet::new();
        for contrast in definitions {
            fence.poll()?;
            if contrast.name.trim().is_empty()
                || contrast
                    .name
                    .chars()
                    .any(|c| c.is_control() || c == '/' || c == '\\')
                || !names.insert(&contrast.name)
            {
                return Err(Condition::InvalidInput.with_message(
                    "contrast names must be unique, nonempty safe filename components",
                ));
            }
            if contrast.factor.trim().is_empty()
                || contrast.level_a.trim().is_empty()
                || contrast.level_b.trim().is_empty()
                || contrast.level_a == contrast.level_b
            {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "contrast '{}' requires a factor and two distinct nonempty levels",
                    contrast.name
                )));
            }
        }
        Ok(())
    }
}
