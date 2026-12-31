//! Project catalogs and transactional storage for RNAA.
#[macro_use(eprintln)]
extern crate rnaa_runtime;

pub mod activity;
mod catalog_enum;
pub mod catalog_home;
pub mod cohorts;
pub mod config;
mod db;
pub mod eligibility;
pub mod engines;
pub mod error;
pub mod export_recovery;
pub mod filesystem;
pub mod fingerprint;
pub mod generations;
pub mod hold;
pub mod jobs;
pub mod layout;
pub mod manifest;
pub mod memory_turn;
pub use rnaa_analysis::metadata;
pub mod model;
pub mod paths;
pub mod process_memory;
pub mod references;
pub mod resources;
pub mod samplesheet;
pub mod shared_store;
pub mod signals;
pub mod state;
pub mod storage_usage;
#[doc(hidden)]
pub mod test_io;
pub mod util;

#[cfg(test)]
mod test_support;

pub use config::{
    CleanupMode, CleanupWhen, CorrConfig, Deseq2Config, DownloadConfig, DownloadPreference,
    ExtractionConfig, FastqRetention, MetadataMergeStrategy, PreprocessQcGate, ProjectConfig,
    ProjectSection, QuantConfig, RefsConfig, ResolverConfig, StorageConfig,
};
pub use db::snapshots as catalog_snapshots;
pub use db::{
    AnalysisInvalidation, Database, StatusCounts, close_idle_connections, enable_connection_reuse,
};
pub use manifest::{ManifestArtifact, StageManifest};
pub use model::{
    ArtifactKind, ArtifactRecord, ContrastSpec, CorrelationMethod, EventRecord, InputRecord,
    InputType, LibraryLayout, MetadataOverrideRecord, OutputMode, PreprocessQcRecord,
    ProjectRecord, ProjectStageRecord, QuantArtifacts, ReferenceBundle, RemoteFile, RemoteFileKind,
    ReportRun, ReportRunQc, ResolvedProject, RunRecord, SharedBlobRecord,
};
pub use paths::ProjectPaths;
pub use rnaa_runtime::Fence;
pub use state::{ProjectStageState, RunState};
