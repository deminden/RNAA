//! Stage interfaces with more than one implementation (native and external
//! quantification; budgeted and plain correlation). Single-implementation
//! stages are plain inherent methods.
use anyhow::Result;

use crate::config::ProjectConfig;
use crate::model::{
    AdjustedMatrix, CorrelationMethod, OutputMode, QuantArtifacts, ReferenceBundle, RunRecord,
    VerifiedFile,
};
use crate::paths::ProjectPaths;

pub trait Quantifier: Send + Sync {
    fn quantify(
        &self,
        run: &RunRecord,
        fastqs: &[VerifiedFile],
        reference: &ReferenceBundle,
        paths: &ProjectPaths,
        config: &ProjectConfig,
    ) -> Result<QuantArtifacts>;
}

pub trait Correlator: Send + Sync {
    fn correlate(
        &self,
        matrix: &AdjustedMatrix,
        method: CorrelationMethod,
        output_mode: &OutputMode,
        threads: usize,
        paths: &ProjectPaths,
        project_id: &str,
    ) -> Result<Vec<std::path::PathBuf>>;
}
