//! Set up a quantification attempt for a temporary test or benchmark project.
use super::{QuantDestination, QuantIndexGroup, RunReads, quant_request_value};
pub(super) use crate::run_attempt::RunAttempt as QuantAttempt;
use crate::test_support;
use anyhow::Result;
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectConfig, ReferenceBundle, RunState,
    generations::OutputGroup,
    model::{QuantArtifacts, VerifiedFile},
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
        reference: &ReferenceBundle,
        fastqs: &[VerifiedFile],
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<QuantArtifacts> {
        let db = self.lease.database();
        let owner = db.job_fence();
        let fence = Fence::join(&owner, fence);
        let inputs: Vec<_> = fastqs.iter().map(ManifestArtifact::from).collect();
        let request =
            quant_request_value(&self.run, &group.index_input().checksum, config, &inputs)?;
        db.set_job_request(&request.digest()?)?;
        group
            .quantify(
                RunReads {
                    run: &self.run,
                    fastqs,
                },
                reference,
                QuantDestination {
                    paths: &self.paths,
                    generation: &self.generation,
                    request: &request,
                    reference_binding: None,
                    inputs,
                    preprocessing_inputs: Vec::new(),
                },
                config,
                &self.resources,
                &fence,
            )
            .map(|produced| produced.artifacts)
    }
}
