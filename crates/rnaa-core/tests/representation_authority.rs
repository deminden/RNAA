//! Controlled authority, publication and recovery contracts; native qualification is separate.
#[path = "representations/authority.rs"]
mod authority;
#[path = "representations/publication.rs"]
mod publication;
#[path = "representations/support.rs"]
mod support;

#[path = "representations/admission.rs"]
mod admission;
#[path = "representations/migration.rs"]
mod migration;
#[path = "representations/readers.rs"]
mod readers;
#[path = "representations/recovery.rs"]
mod recovery;
#[path = "representations/retention.rs"]
mod retention;
#[path = "representations/sharing.rs"]
mod sharing;
#[path = "representations/storage_support.rs"]
mod storage_support;

#[path = "representations/local_fixture.rs"]
mod local_fixture;
