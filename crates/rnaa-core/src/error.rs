//! Conditions that callers and tests branch on, carried inside `anyhow` chains.
//!
//! Most RNAA errors are messages for the user and stay plain `anyhow` text.
//! A few conditions decide what a caller does next (stop quietly, retry later,
//! fix the configuration), and tests should be able to recognise them without
//! matching on wording. Those are tagged here. Tagging does not change the
//! displayed message or chain.
use crate::resources::ResourceAdmissionError;
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Condition {
    /// The owning job was cancelled, lost its lease, or was replaced.
    Cancelled,
    /// Shared resource admission refused or could not satisfy the request.
    ResourceRefused,
    /// `rnaa.toml` (or an override) failed validation.
    InvalidConfiguration,
}

/// An error tagged with a [`Condition`]. Displays exactly as the wrapped error.
#[derive(Debug)]
pub struct Tagged {
    condition: Condition,
    inner: anyhow::Error,
}

impl fmt::Display for Tagged {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // Only the outermost message; the causes follow through `source`.
        write!(f, "{}", self.inner)
    }
}

impl std::error::Error for Tagged {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.inner.source()
    }
}

/// Tag `error` with `condition`, keeping its message and causes.
pub fn tag(error: anyhow::Error, condition: Condition) -> anyhow::Error {
    anyhow::Error::new(Tagged {
        condition,
        inner: error,
    })
}

/// The first condition found along `error`'s chain, outermost first.
pub fn condition(error: &anyhow::Error) -> Option<Condition> {
    for cause in error.chain() {
        if let Some(tagged) = cause.downcast_ref::<Tagged>() {
            return Some(tagged.condition);
        }
        if cause.is::<ResourceAdmissionError>() {
            return Some(Condition::ResourceRefused);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tagging_keeps_the_message_and_chain() {
        let plain = anyhow::anyhow!("root cause").context("outer");
        let tagged = tag(
            anyhow::anyhow!("root cause").context("outer"),
            Condition::Cancelled,
        );
        assert_eq!(format!("{plain:#}"), format!("{tagged:#}"));
        assert_eq!(tagged.to_string(), "outer");
        assert_eq!(condition(&tagged), Some(Condition::Cancelled));
        assert_eq!(condition(&plain), None);
        let wrapped = tagged.context("caller");
        assert_eq!(condition(&wrapped), Some(Condition::Cancelled));
    }

    #[test]
    fn admission_errors_are_resource_refusals() {
        let error = anyhow::Error::new(ResourceAdmissionError::new(anyhow::anyhow!("full")))
            .context("stage");
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    }
}
