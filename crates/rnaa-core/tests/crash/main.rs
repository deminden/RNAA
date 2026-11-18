//! `rnaa-core` tests that re-run this binary as a child process (crash
//! recovery and subprocess ownership). They live in their own binary so the
//! child runs only the named worker test; names passed to `--exact` carry
//! the module path.
#![deny(clippy::disallowed_methods)]

#[path = "../representations/storage_support.rs"]
mod storage_support;
#[path = "../representations/support.rs"]
mod support;

#[path = "../representation_publication_crash.rs"]
mod representation_publication_crash;
#[path = "../representation_sharing_crash.rs"]
mod representation_sharing_crash;
#[path = "../retained_views_crash.rs"]
mod retained_views_crash;
#[path = "../shared_copy_crash.rs"]
mod shared_copy_crash;
#[path = "../subprocess.rs"]
mod subprocess;
