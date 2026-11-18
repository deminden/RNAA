//! Integration tests kept out of the shared `it` binary. The download worker
//! publication test asserts the shared-store owner count right after a refused
//! publication; with the full suite running in one process it failed in two
//! of three runs, so it keeps the smaller process it had before WP5.1.
#![deny(clippy::disallowed_methods)]

#[path = "../support/mod.rs"]
#[allow(dead_code, unused_imports)]
mod support;

#[path = "../download_worker_integration.rs"]
mod download_worker_integration;
