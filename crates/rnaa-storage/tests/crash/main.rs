//! `rnaa-storage` tests that re-run this binary as a child process (crash
//! recovery and inherited locks). They live in their own binary so the
//! child runs only the named worker test; names passed to `--exact` carry
//! the module path.
#![deny(clippy::disallowed_methods)]

#[cfg(unix)]
#[path = "../blob_handoff.rs"]
mod blob_handoff;
#[path = "../shared_copy_crash.rs"]
mod shared_copy_crash;
