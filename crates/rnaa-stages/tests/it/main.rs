//! All `rnaa-stages` integration tests in one binary (WP5.1). Each module is the
//! former standalone test file, loaded in place so its fixtures and
//! support paths resolve exactly as before.
#![deny(clippy::disallowed_methods)]

#[path = "../correlation_properties.rs"]
mod correlation_properties;
#[path = "../correlation_resources.rs"]
mod correlation_resources;
#[path = "../import_properties.rs"]
mod import_properties;
#[path = "../module_resources.rs"]
mod module_resources;
#[path = "../scientific_reference.rs"]
mod scientific_reference;
#[path = "../support/mod.rs"]
mod support;
