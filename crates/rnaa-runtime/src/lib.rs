//! Process-wide execution primitives that every RNAA crate may depend on.
//!
//! This crate has no dependency on the catalog, storage or formats, so the
//! lowest layers (`rnaa-formats`) can use it as well as the orchestration.
#![forbid(unsafe_code)]

mod copying_reader;
pub mod encoding;
pub mod error;
mod fence;
pub mod file_identity;
pub mod json;
pub mod metrics;
pub mod output;
pub mod sha256;
mod sorted_words;
pub mod spare;
#[doc(hidden)]
pub mod test_wait;
pub mod throttle;
pub mod usage;

pub use copying_reader::CopyingReader;
pub use fence::{DeadlineReason, Fence, FenceProbe};
pub use sorted_words::visit_sorted_words;
pub use throttle::ProbeThrottle;

/// Accept zero or one match. Stop at the second match and report ambiguity.
pub fn at_most_one<T, E>(
    mut matches: impl Iterator<Item = T>,
    ambiguous: impl FnOnce() -> E,
) -> Result<Option<T>, E> {
    let first = matches.next();
    if first.is_some() && matches.next().is_some() {
        return Err(ambiguous());
    }
    Ok(first)
}

/// Select a match only when it is present and unique.
pub fn exactly_one<T>(matches: impl Iterator<Item = T>) -> Option<T> {
    at_most_one(matches, || ()).ok().flatten()
}

pub fn sanitize_basename(raw: &str) -> String {
    raw.chars()
        .map(|ch| match ch {
            'A'..='Z' | 'a'..='z' | '0'..='9' | '.' | '_' | '-' => ch,
            _ => '_',
        })
        .collect()
}
