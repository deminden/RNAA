//! Process-wide execution primitives that every RNAA crate may depend on.
//!
//! This crate has no dependency on the catalog, storage or formats, so the
//! lowest layers (`rnaa-formats`) can use it as well as the orchestration.
#![forbid(unsafe_code)]

pub mod metrics;
#[doc(hidden)]
pub mod test_wait;
pub mod throttle;

pub use throttle::ProbeThrottle;
