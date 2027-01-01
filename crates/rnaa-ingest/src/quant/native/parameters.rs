//! What the manifest of a quantified run says about how it was counted.
use super::*;

#[derive(serde::Serialize)]
pub(super) struct QuantParameters<'a> {
    pub engine: &'static str,
    pub engine_version: &'static str,
    pub algorithm_version: u32,
    pub payload_format: &'static str,
    pub preprocess_requested: bool,
    pub strand: QuantStrand,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub library_orientation: Option<orientation::Evidence>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unique_counts: Option<unique::Summary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub library: Option<UsedLibrary>,
    pub threads: usize,
    pub match_cache: MatchCacheParameters,
    pub layout: &'static str,
    pub single_fragment_length: Option<f64>,
    pub single_fragment_sd: Option<f64>,
    pub index: String,
    pub index_sha256: &'a str,
    pub index_execution: &'a QuantIndexStats,
    pub resource_execution: QuantExecution,
    pub fastq_execution: FastqSummary,
    pub reference_manifest: String,
    // Retain preprocessing provenance when only the trimmed reads remain.
    pub input_lineage: Vec<ManifestArtifact>,
}

/// How the reads were used, if not as two files or one of a declared layout.
#[derive(serde::Serialize)]
pub(super) struct UsedLibrary {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub declared_layout: Option<&'static str>,
    pub layout_used: &'static str,
    #[serde(flatten)]
    pub taken_from_reads: Option<crate::joined::Facts>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pairing_check: Option<pairing::PairingCheck>,
}

impl UsedLibrary {
    pub fn new(run: &RunRecord, pairing_check: Option<pairing::PairingCheck>) -> Option<Self> {
        let change = run.layout_change();
        (change.is_some() || pairing_check.is_some()).then(|| Self {
            declared_layout: change.map(|change| change.evidence.declared_layout.as_str()),
            layout_used: run.library_layout.as_str(),
            taken_from_reads: change.map(Into::into),
            pairing_check,
        })
    }
}

#[derive(serde::Serialize)]
pub(super) struct MatchCacheParameters {
    pub scope: &'static str,
    pub requested_bytes: usize,
    pub allocated_bytes: u64,
    pub mapping_workers: usize,
}

#[derive(serde::Serialize)]
pub(super) struct QuantExecution {
    pub estimate: resources::QuantResources,
    pub reservations: Vec<ReservationSnapshot>,
}
