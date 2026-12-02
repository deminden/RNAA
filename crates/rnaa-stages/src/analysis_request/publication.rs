//! Cancellable analysis witnesses and atomic streamed metadata publication.
use super::*;
use rnaa_storage::model::{ArtifactKind, StageOutput};
use std::path::PathBuf;

#[derive(Serialize)]
struct AnalysisManifestFields<'a> {
    configuration_observation: &'a Option<super::policy::ObservedConfig>,
}

impl<P: Serialize> AnalysisRequest<P> {
    /// Count the borrowed descriptor during fixed-buffer publication planning.
    /// The digest is always 64 hexadecimal bytes; computing it can wait until
    /// the complete metadata working set has been admitted.
    pub fn publication_metadata_bytes(&self, fence: &Fence<'_>) -> Result<u64> {
        rnaa_storage::util::json_size_checked(&self.descriptor("0".repeat(64)), fence)
    }
    fn descriptor(
        &self,
        request_sha256: String,
    ) -> AnalysisDescriptor<&StageRequest<P>, &[ManifestArtifact], &ObservedConfig> {
        AnalysisDescriptor {
            schema_version: 1,
            request_sha256,
            request: &self.request,
            input_witnesses: Some(&self.inputs),
            configuration_observation: self.policy.as_ref(),
        }
    }
    /// Bind a verified producer and its outputs to the request and seal the manifest.
    pub fn write_manifest(
        &self,
        mut manifest: StageManifest,
        outputs: &mut Vec<StageOutput>,
        files: &mut BTreeMap<PathBuf, ManifestArtifact>,
        (kind, path): (&str, &Path),
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.verify_inputs(fence)?;
        manifest.input_artifacts.clone_from(&self.inputs);
        manifest.output_artifacts.clear();
        for (_, output) in outputs.iter() {
            if !files.contains_key(output) {
                let witness = ManifestArtifact::snapshot_checked("ANALYSIS_OUTPUT", output, fence)?;
                files.insert(output.into(), witness);
            }
            manifest
                .output_artifacts
                .push(files[output].with_kind("ANALYSIS_OUTPUT"));
        }
        manifest.set_request(&self.request, &self.request.digest()?)?;
        manifest.extend_parameters(&AnalysisManifestFields {
            configuration_observation: &self.policy,
        })?;
        let witness = ManifestArtifact::write_json_checked(kind, path, &manifest, maximum, fence)?;
        files.insert(path.to_owned(), witness);
        outputs.push((ArtifactKind::Manifest, path.to_owned()));
        Ok(())
    }

    pub fn write_descriptor(
        &self,
        path: &Path,
        max_json_bytes: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        fence.poll()?;
        // Borrow the request and witnesses rather than cloning them into a
        // second serde_json::Value tree just to write the descriptor.
        let descriptor = self.descriptor(self.request.digest()?);
        ManifestArtifact::write_json_checked("MANIFEST", path, &descriptor, max_json_bytes, fence)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::fingerprint::InputIdentity;
    use std::time::Duration;

    #[test]
    fn manifest_publication_preserves_metadata_on_refusal_or_cancellation() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let path = temp.path().join("manifest.json");
        let output = temp.path().join("output.tsv");
        let descriptor = temp.path().join("request.json");
        let source = temp.path().join("source.tsv");
        fs::write(&source, "source")?;
        let input = ManifestArtifact::snapshot("SOURCE", &source)?;
        fs::write(&output, "x".repeat(2 * 1024 * 1024))?;
        let plan = AnalysisRequest {
            request: StageRequest::new("corr", 2, true)
                .with_inputs(vec![InputIdentity::from(&input)]),
            inputs: vec![input],
            policy: None,
            observations: vec![],
        };
        let base = StageManifest {
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            ..StageManifest::completed("corr", "project", String::new())
        };
        ManifestArtifact::write_json_checked("MANIFEST", &path, &base, None, &Fence::never())?;
        let original = fs::read(&path)?;
        let publish = |limit, fence: &Fence<'_>| -> Result<_> {
            let mut witnesses = BTreeMap::new();
            let mut outputs = vec![(ArtifactKind::CorrEdges, output.clone())];
            plan.write_manifest(
                base.clone(),
                &mut outputs,
                &mut witnesses,
                ("MANIFEST", &path),
                limit,
                fence,
            )?;
            assert_eq!(
                outputs.last(),
                Some(&(ArtifactKind::Manifest, path.clone()))
            );
            assert_eq!(witnesses.len(), outputs.len());
            Ok(witnesses)
        };
        let error = publish(Some(original.len() as u64), &Fence::never()).unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::ResourceRefused)
        );
        assert_eq!(fs::read(&path)?, original);
        let probe = || {
            if fs::read_dir(temp.path())?.count() > 3 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = publish(None, &Fence::with_interval(&probe, Duration::ZERO)).unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::Cancelled)
        );
        assert_eq!(fs::read(&path)?, original);
        assert_eq!(fs::read_dir(temp.path())?.count(), 3);
        fs::write(&descriptor, "old")?;
        assert!(
            plan.write_descriptor(&descriptor, Some(1), &Fence::never())
                .is_err()
        );
        assert_eq!(fs::read(&descriptor)?, b"old");
        let sealed = publish(None, &Fence::never())?;
        for file in sealed.into_values() {
            assert!(file.matches_file()?);
        }
        let output = plan.write_descriptor(&descriptor, None, &Fence::never())?;
        assert_eq!(output, ManifestArtifact::snapshot("MANIFEST", &descriptor)?);
        let written: serde_json::Value = serde_json::from_slice(&fs::read(&descriptor)?)?;
        assert_eq!(
            plan.publication_metadata_bytes(&Fence::never())?,
            serde_json::to_vec(&written)?.len() as u64
        );
        let manifest: StageManifest = serde_json::from_slice(&fs::read(&path)?)?;
        assert!(manifest.records_request(&plan.request, &plan.request.digest()?)?);
        assert_eq!(manifest.schema_version, 1);
        for artifacts in [&manifest.input_artifacts, &manifest.output_artifacts] {
            assert!(!artifacts.is_empty());
            for artifact in artifacts {
                assert!(artifact.matches_file()?, "{}", artifact.path);
            }
        }
        Ok(())
    }
}
