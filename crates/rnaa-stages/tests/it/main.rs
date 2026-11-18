//! All `rnaa-stages` integration tests in one binary (WP5.1). Each module is the
//! former standalone test file, loaded in place so its fixtures and
//! support paths resolve exactly as before.
#![deny(clippy::disallowed_methods)]

#[path = "../scientific_representation_inputs/fixture.rs"]
mod representation_fixture;

#[path = "../abundance_representation_inputs.rs"]
mod abundance_representation_inputs;
#[path = "../correlation_properties.rs"]
mod correlation_properties;
#[path = "../correlation_resources.rs"]
mod correlation_resources;
#[path = "../extract.rs"]
mod extract;
#[path = "../import_properties.rs"]
mod import_properties;
#[path = "../module_resources.rs"]
mod module_resources;
#[path = "../representation_publication.rs"]
mod representation_publication;
#[path = "../scientific_reference.rs"]
mod scientific_reference;
#[path = "../scientific_representation_inputs.rs"]
mod scientific_representation_inputs;
#[path = "../scientific_representation_planning.rs"]
mod scientific_representation_planning;
