//! Byte-ownership fixtures; native CLI qualification separately checks numerical
//! formats and exports. These cases exercise the original sealed contract.
#![cfg(unix)]
#[path = "retained_views/admission.rs"]
mod admission;
#[path = "retained_views/history.rs"]
mod history;
#[path = "retained_views/inputs.rs"]
mod inputs;
#[path = "retained_views/metadata.rs"]
mod metadata;
#[path = "retained_views/publication.rs"]
mod publication;
#[path = "retained_views/recovery.rs"]
mod recovery;
#[path = "retained_views/references.rs"]
mod references;
#[path = "retained_views/support.rs"]
mod support;
