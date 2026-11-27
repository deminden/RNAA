//! `rnaa-storage` tests that re-run this binary as a child process (crash
//! recovery and subprocess ownership). They live in their own binary so the
//! child runs only the named worker test; names passed to `--exact` carry
//! the module path.
#![deny(clippy::disallowed_methods)]

#[path = "../retained_views_crash.rs"]
mod retained_views_crash;
#[path = "../shared_copy_crash.rs"]
mod shared_copy_crash;
#[path = "../subprocess.rs"]
mod subprocess;
