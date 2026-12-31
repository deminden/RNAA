//! Set up a quantification attempt for a temporary test or benchmark project.
use super::{QuantDestination, QuantIndexGroup, QuantReference, quant_request};
pub(super) use crate::run_attempt::RunAttempt as QuantAttempt;
use crate::test_support;
use anyhow::Result;
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectConfig, RunState, generations::OutputGroup,
    model::QuantArtifacts,
};
use std::path::Path;

impl QuantAttempt {
    pub fn prepare(
        root: &Path,
        accession: &str,
        layout: LibraryLayout,
        config: &ProjectConfig,
    ) -> Result<Self> {
        let run = test_support::run_record("fixture", accession, layout, RunState::Verified);
        Self::start(root, run, config, OutputGroup::Quant)
    }

    pub fn quantify(
        &self,
        group: &QuantIndexGroup,
        index_path: &Path,
        fastqs: &[ManifestArtifact],
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<QuantArtifacts> {
        let db = self.lease.database();
        let owner = db.job_fence();
        let fence = Fence::join(&owner, fence);
        let reference = QuantReference {
            index: &group.index_input().checksum,
            mapping: "",
        };
        let request = quant_request(&self.run, reference, config, fastqs);
        db.set_job_request(&request.digest()?)?;
        group
            .quantify(
                &self.run,
                index_path,
                QuantDestination {
                    paths: &self.paths,
                    generation: &self.generation,
                    request: &request,
                    reference_manifest: &index_path.with_file_name("unused-manifest.json"),
                    reference_binding: None,
                    inputs: fastqs.to_vec(),
                    extraction: None,
                    preprocessing_inputs: Vec::new(),
                },
                config,
                &self.resources,
                &fence,
            )
            .map(|produced| produced.artifacts)
    }
}
