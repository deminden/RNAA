//! Dependency-free encoding provenance shared with concrete numerical codecs.
use super::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConversionKind {
    Quant,
    Counts,
    Expression,
    DenseCorrelation,
    DeResults,
    SizeFactors,
}

/// Conversion provenance, separate from the original producer/request/engine.
/// Paths are operational staging witnesses until durable project publication.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConversionReceipt {
    pub contract: String,
    pub converter_version: String,
    pub dependency_lock_sha256: String,
    pub converter_build_sha256: String,
    pub kind: ConversionKind,
    pub source: ManifestArtifact,
    pub derived: ManifestArtifact,
    pub rows: u64,
    pub columns: u64,
    pub annotated: bool,
    pub semantic_sha256: String,
}
