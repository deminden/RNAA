//! The files of a counted run.
use super::*;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QuantArtifacts {
    pub run_accession: String,
    pub out_dir: PathBuf,
    pub abundance_h5: PathBuf,
    pub run_info_json: PathBuf,
    /// Written only when unique fragments were requested.
    pub unique_counts: PathBuf,
    /// Mean and spread of the bootstrap samples, unless there are none.
    pub bootstrap_summary: PathBuf,
    /// Every bootstrap sample, in the file format of kallisto.
    pub bootstraps: PathBuf,
    /// Reads by the set of transcripts that they fit.
    pub classes: PathBuf,
    pub manifest_path: PathBuf,
}

impl QuantArtifacts {
    pub const ABUNDANCE_H5: &str = "abundance.h5";
    pub const RUN_INFO: &str = "run_info.json";
    pub const UNIQUE_COUNTS: &str = "unique_counts.tsv";
    pub const BOOTSTRAP_SUMMARY: &str = "bootstrap_summary.h5";
    pub const BOOTSTRAPS: &str = "bootstraps.h5";
    pub const CLASSES: &str = "classes.kec";
    pub const MANIFEST: &str = "rnaa_quant_manifest.json";
    pub const EXTERNAL_ABUNDANCE: &str = "abundance.tsv";
    /// Trimming report that came with counts from outside.
    pub const EXTERNAL_TRIMMING: &str = "fasterp.json";
    pub const EXTERNAL_DECLARATION: &str = "rnaa_quant_import.json";
    pub const DATA_KINDS: [ArtifactKind; 2] =
        [ArtifactKind::QuantAbundanceH5, ArtifactKind::QuantRunInfo];

    pub fn for_run(paths: &crate::ProjectPaths, run: &str) -> Self {
        Self::in_directory(run, paths.quant_run_dir(run))
    }

    pub fn in_directory(run: &str, out_dir: PathBuf) -> Self {
        Self {
            run_accession: run.into(),
            abundance_h5: out_dir.join(Self::ABUNDANCE_H5),
            run_info_json: out_dir.join(Self::RUN_INFO),
            unique_counts: out_dir.join(Self::UNIQUE_COUNTS),
            bootstrap_summary: out_dir.join(Self::BOOTSTRAP_SUMMARY),
            bootstraps: out_dir.join(Self::BOOTSTRAPS),
            classes: out_dir.join(Self::CLASSES),
            manifest_path: out_dir.join(Self::MANIFEST),
            out_dir,
        }
    }

    /// Files that a run has only if they were asked for.
    pub fn optional_paths(&self) -> [(ArtifactKind, &Path); 4] {
        [
            (ArtifactKind::QuantUniqueCounts, &self.unique_counts),
            (ArtifactKind::QuantBootstrapSummary, &self.bootstrap_summary),
            (ArtifactKind::QuantBootstraps, &self.bootstraps),
            (ArtifactKind::QuantClasses, &self.classes),
        ]
    }

    pub fn data_paths(&self) -> [&Path; 2] {
        [&self.abundance_h5, &self.run_info_json]
    }
}
