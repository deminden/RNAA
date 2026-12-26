//! Conditions that callers and tests branch on, carried inside `anyhow` chains.
//!
//! Most RNAA errors are messages for the user and stay plain `anyhow` text.
//! A few conditions decide what a caller does next (stop quietly, retry later,
//! fix the configuration), and tests should be able to recognise them without
//! matching on wording. Those are tagged here. Tagging does not change the
//! displayed message or chain.
use crate::resources::ResourceAdmissionError;
use rnaa_runtime::error::error_cause;
pub(crate) use rnaa_runtime::error::probe_io_error;
pub use rnaa_runtime::error::{Condition, Need, Tagged, find, io_error, need, needs, tag};
mod failure;
pub use failure::{Failure, FailureClass};

/// The first explicit condition, including reader payloads. Admission errors
/// without an explicit condition report resource refusal.
pub fn condition(error: &anyhow::Error) -> Option<Condition> {
    let mut next = Some(error.as_ref() as &(dyn std::error::Error + 'static));
    let mut admission_refusal = false;
    while let Some(cause) = next {
        if let Some(condition) = Condition::from_cause(cause) {
            return Some(condition);
        }
        admission_refusal |= cause.is::<ResourceAdmissionError>();
        next = if let Some(csv::ErrorKind::Io(io)) =
            cause.downcast_ref::<csv::Error>().map(csv::Error::kind)
        {
            // csv exposes the read error through kind rather than source.
            Some(io)
        } else {
            error_cause(cause)
        };
    }
    admission_refusal.then_some(Condition::ResourceRefused)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;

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

    #[test]
    fn reader_errors_keep_the_rendered_message_and_condition() {
        let error = tag(anyhow::anyhow!("lease lost"), Condition::Cancelled).context("scan");
        let io = io_error(io::ErrorKind::Other, error);
        assert_eq!(io.to_string(), "scan: lease lost");
        let error = anyhow::Error::new(io).context("parse");
        assert_eq!(format!("{error:#}"), "parse: scan: lease lost");
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert_eq!(
            condition(&io::Error::from(io::ErrorKind::PermissionDenied).into()),
            None
        );
    }
}
