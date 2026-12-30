//! The kinds of results that are published together.
use super::*;

crate::catalog_enum::catalog_enum! {
    #[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, clap::ValueEnum)]
    #[serde(rename_all = "lowercase")]
    pub enum OutputGroup {
        Refs => "refs",
        Download => "download",
        Extract => "extract",
        Preprocess => "preprocess",
        Quant => "quant",
        De => "de",
        Corr => "corr",
    }
    invalid = "unknown output group: "
}
impl OutputGroup {
    pub(super) fn run_scoped(self) -> bool {
        matches!(
            self,
            Self::Download | Self::Extract | Self::Preprocess | Self::Quant
        )
    }

    pub(crate) fn allows_pruned_inputs(self) -> bool {
        matches!(self, Self::Download | Self::Extract | Self::Preprocess)
    }

    pub(super) fn caches_payload_digests(self) -> bool {
        self.allows_pruned_inputs() || self == Self::Refs
    }

    pub(super) fn attempt_subject<'a>(
        self,
        project: &'a str,
        run: Option<&'a str>,
        resource: &'a str,
    ) -> Result<&'a str> {
        match self {
            Self::Refs => {
                anyhow::ensure!(run.is_none(), "reference generation cannot belong to a run");
                resource
                    .strip_prefix("reference:")
                    .context("reference job requires a reference resource")
            }
            Self::De | Self::Corr => {
                anyhow::ensure!(
                    run.is_none(),
                    "analysis generation requires a project subject"
                );
                Ok(project)
            }
            _ => run.context("ingest generation requires a run subject"),
        }
    }

    /// Registered artifact kinds eligible for shared payload views.
    /// Callers still verify the producer contract and ownership of each file.
    pub fn shared_payload_kinds(self) -> &'static [crate::ArtifactKind] {
        use crate::ArtifactKind::*;
        match self {
            Self::Refs => &[
                ReferenceCdna,
                ReferenceGtf,
                ReferenceIndex,
                ReferenceTx2Gene,
                ReferenceGeneAnnotation,
            ],
            Self::Download => &[FastqR1, FastqR2, FastqSingle, Sra],
            Self::Extract => &crate::ArtifactKind::RAW_FASTQS,
            Self::Preprocess => &crate::ArtifactKind::TRIMMED_FASTQS,
            Self::Quant => &[QuantAbundanceH5],
            Self::De => &[
                Counts,
                UniqueForward,
                UniqueReverse,
                NormalizedCounts,
                SizeFactors,
                Vst,
                DeTable,
                TranscriptDeTable,
                TranscriptCounts,
            ],
            Self::Corr => &[
                CorrEdges,
                CorrDense,
                CorrModules,
                EnrichmentTable,
                AdjustedMatrix,
                SelectedMatrix,
            ],
        }
    }
}
