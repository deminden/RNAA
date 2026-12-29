//! Error conditions shared by the scientific libraries and their callers.
use std::{error::Error, fmt, io};

#[derive(
    Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize, thiserror::Error,
)]
#[serde(rename_all = "snake_case")]
pub enum Condition {
    /// The owning job was cancelled, lost its lease, or was replaced.
    #[error("cancelled")]
    Cancelled,
    /// Admission refused the request or an input exceeded a configured resource limit.
    #[error("resource refused")]
    ResourceRefused,
    /// `rnaa.toml` (or an override) failed validation.
    #[error("invalid configuration")]
    InvalidConfiguration,
    /// An input no longer matches the version selected for the operation.
    #[error("input changed")]
    InputChanged,
    /// Input fails its format, layout, or scientific model requirements.
    #[error("invalid input")]
    InvalidInput,
}

impl Condition {
    /// Create an error with this condition and a specific diagnostic.
    pub fn with_message(self, message: impl fmt::Display) -> anyhow::Error {
        tag(anyhow::Error::msg(message.to_string()), self)
    }

    /// Classify one error in a cause chain. Reader adapters unwrap their own errors.
    pub fn from_cause(cause: &(dyn std::error::Error + 'static)) -> Option<Self> {
        cause
            .downcast_ref::<Tagged>()
            .and_then(|tagged| tagged.condition.or_else(|| condition(&tagged.inner)))
            .or_else(|| cause.downcast_ref::<Self>().copied())
    }
}

/// What has to change before the same work can succeed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Need {
    /// A key of `rnaa.toml`, or a column of a metadata table.
    Setting(&'static str),
    /// `cpu`, `memory` or `disk`.
    Resource(&'static str),
    /// Nothing: other work had what this one needs, and it can be repeated.
    Turn,
}

impl Need {
    /// The resource that an admission decision names.
    pub fn resource(name: &str) -> Self {
        Self::Resource(match name {
            "CPU" => "cpu",
            "disk" => "disk",
            _ => "memory",
        })
    }
}

/// An error tagged with a [`Condition`] or a [`Need`]. Displays exactly as the
/// wrapped error.
#[derive(Debug)]
pub struct Tagged {
    condition: Option<Condition>,
    need: Option<Need>,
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
        condition: Some(condition),
        need: None,
        inner: error,
    })
}

/// Name what has to change, keeping the message, causes and condition.
pub fn needs(error: anyhow::Error, need: Need) -> anyhow::Error {
    anyhow::Error::new(Tagged {
        condition: None,
        need: Some(need),
        inner: error,
    })
}

/// Find the outermost named need, also inside tagged errors.
pub fn need(error: &anyhow::Error) -> Option<Need> {
    std::iter::successors(Some(error.as_ref()), |cause| error_cause(*cause)).find_map(|cause| {
        let tagged = cause.downcast_ref::<Tagged>()?;
        tagged.need.or_else(|| need(&tagged.inner))
    })
}

/// Find an error of a type, also inside tagged errors and I/O adapters.
pub fn find<T: Error + 'static>(error: &anyhow::Error) -> Option<&T> {
    std::iter::successors(Some(error.as_ref()), |cause| error_cause(*cause)).find_map(|cause| {
        cause
            .downcast_ref::<T>()
            .or_else(|| find(&cause.downcast_ref::<Tagged>()?.inner))
    })
}

#[derive(Debug, thiserror::Error)]
#[error("{error:#}")]
struct IoFailure {
    error: anyhow::Error,
}

/// Keep the original diagnostic and condition through an I/O adapter.
pub fn io_error(kind: io::ErrorKind, error: anyhow::Error) -> io::Error {
    io::Error::new(kind, IoFailure { error })
}

pub fn probe_io_error(error: anyhow::Error) -> io::Error {
    io_error(io::ErrorKind::Other, error)
}

/// Find an explicit condition through error contexts and I/O adapters.
pub fn condition(error: &anyhow::Error) -> Option<Condition> {
    std::iter::successors(Some(error.as_ref()), |cause| error_cause(*cause))
        .find_map(Condition::from_cause)
}

/// Inspect an I/O payload without altering the error chain shown to the user.
pub fn error_cause<'a>(cause: &'a (dyn Error + 'static)) -> Option<&'a (dyn Error + 'static)> {
    if let Some(io) = cause.downcast_ref::<io::Error>() {
        // io::Error::source skips the custom payload itself.
        io.get_ref().map(|inner| inner as &(dyn Error + 'static))
    } else if let Some(failure) = cause.downcast_ref::<IoFailure>() {
        Some(failure.error.as_ref())
    } else {
        cause.source()
    }
}
