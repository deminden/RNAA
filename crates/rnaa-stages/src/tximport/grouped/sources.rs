//! Only these newly created pooled witnesses bypass the original-source bundle.
use crate::abundance_source::{AbundanceSource, AbundanceSources};
use anyhow::Result;
use rnaa_core::ManifestArtifact;

pub(super) struct WithPooled<'a, S> {
    pub original: &'a S,
    pub pooled: &'a [ManifestArtifact],
}
impl<S: AbundanceSources> AbundanceSources for WithPooled<'_, S> {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>> {
        if self.pooled.iter().any(|owned| {
            owned.path == logical.path
                && owned.bytes == logical.bytes
                && owned.checksum == logical.checksum
                && owned.checksum_type == logical.checksum_type
        }) {
            Ok(AbundanceSource::Original(logical))
        } else {
            self.original.source(logical)
        }
    }
}
