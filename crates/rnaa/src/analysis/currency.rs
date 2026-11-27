//! Scientific settings and source checks shared by DE and correlation.
use crate::{quality, reference};
use anyhow::Result;
use rnaa_stages::analysis_request::{AnalysisRequest, PendingSettings};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, ReferenceBundle,
    references::{ReferenceScope, ReferenceSelection},
};

pub(super) struct AnalysisCurrency {
    pub config: ProjectConfig,
    pub settings: PendingSettings,
    pub reference: ReferenceBundle,
    pub reference_guard: ReferenceSelection,
    pub eligibility: quality::Snapshot,
}

pub(super) fn pin_reference(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
) -> Result<(ReferenceBundle, ReferenceSelection)> {
    let bundle = rnaa_ingest::refs::ensure_reference(paths, db, config)?;
    let selection = reference::pin(db, &bundle, config, ReferenceScope::Analysis)?;
    Ok((bundle, selection))
}

impl AnalysisCurrency {
    pub fn bind<P>(
        &self,
        request: &mut AnalysisRequest<P>,
        metadata: &ManifestArtifact,
    ) -> Result<()> {
        self.eligibility.bind(request)?;
        super::inputs::bind_metadata(request, metadata);
        reference::bind(request, &self.reference_guard)
    }

    pub fn verify_current<P>(
        &self,
        db: &Database,
        request: &AnalysisRequest<P>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.reference_guard
            .verify_current(db, &self.config, ReferenceScope::Analysis, fence)?;
        self.eligibility.verify_current(db, &self.config, fence)?;
        self.settings
            .verify_current(db, &self.config, request, fence)?;
        request.verify_inputs(fence)
    }

    pub fn publish_settings<P>(&self, db: &Database, request: &AnalysisRequest<P>) -> Result<()> {
        self.reference_guard
            .verify_catalog(db, &self.config, ReferenceScope::Analysis)?;
        self.eligibility.verify_catalog(db, &self.config)?;
        self.settings.publish(db, &self.config, request)
    }
}
