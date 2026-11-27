//! Cancellable analysis witnesses and atomic streamed metadata publication.
use super::*;
use std::{collections::btree_map::Entry, path::PathBuf};

#[derive(Serialize)]
struct Descriptor<'a, P> {
    schema_version: u32,
    request_sha256: String,
    request: &'a StageRequest<P>,
    input_witnesses: &'a [ManifestArtifact],
    configuration_observation: &'a Option<super::policy::ObservedConfig>,
}

#[derive(Serialize)]
struct AnalysisManifestFields<'a> {
    configuration_observation: &'a Option<super::policy::ObservedConfig>,
}

/// Agree on each producer digest and authenticate its file once.
pub fn verify_producer_payloads<'a>(
    declared: impl IntoIterator<Item = &'a ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<BTreeMap<PathBuf, ManifestArtifact>> {
    let mut files = BTreeMap::<PathBuf, ManifestArtifact>::new();
    for file in declared {
        fence.poll()?;
        match files.entry(PathBuf::from(&file.path)) {
            Entry::Occupied(previous) if previous.get().same_content(file) => {}
            Entry::Occupied(_) => {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "analysis producer witnesses disagree: {}",
                    file.path,
                )));
            }
            Entry::Vacant(entry) => {
                if file.checksum_type != "sha256" || !file.matches_file_checked(fence)? {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "analysis producer output changed before sealing: {}",
                        file.path,
                    )));
                }
                entry.insert(file.clone());
            }
        }
    }
    Ok(files)
}

impl<P: Serialize> AnalysisRequest<P> {
    /// Count the borrowed descriptor during fixed-buffer publication planning.
    /// The digest is always 64 hexadecimal bytes; computing it can wait until
    /// the complete metadata working set has been admitted.
    pub fn publication_metadata_bytes(&self, fence: &Fence<'_>) -> Result<u64> {
        rnaa_storage::util::json_size_checked(&self.descriptor("0".repeat(64)), fence)
    }
    fn descriptor(&self, request_sha256: String) -> Descriptor<'_, P> {
        Descriptor {
            schema_version: 1,
            request_sha256,
            request: &self.request,
            input_witnesses: &self.inputs,
            configuration_observation: &self.policy,
        }
    }
    /// An optional cap applies separately to the consumed base manifest and the
    /// replacement JSON. It does not replace the caller's memory/disk admission.
    pub fn seal(
        &self,
        base: &ManifestArtifact,
        outputs: &[PathBuf],
        max_json_bytes: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        self.verify_inputs(fence)?;
        let path = Path::new(&base.path);
        if max_json_bytes.is_some_and(|maximum| base.bytes > maximum) {
            return Err(Condition::ResourceRefused
                .with_message("analysis manifest exceeds its admitted encoded-byte limit"));
        }
        let manifest: StageManifest = base.read_json_checked(fence)?.ok_or_else(|| {
            Condition::InputChanged.with_message(format_args!(
                "invalid analysis producer manifest: {}",
                base.path
            ))
        })?;
        // Keep the producer's numerical output digests through publication.
        let declared = manifest
            .output_artifacts
            .iter()
            .chain(&manifest.input_artifacts)
            .filter(|file| {
                let path = Path::new(&file.path);
                path.extension().is_some_and(|ext| ext == "h5")
                    && outputs.iter().any(|output| output == path)
            });
        let mut producer = verify_producer_payloads(declared, fence)?;
        self.write_manifest(
            manifest,
            outputs.iter().map(PathBuf::as_path),
            &mut producer,
            ("ANALYSIS_MANIFEST", path),
            max_json_bytes,
            fence,
        )
    }

    /// Bind a verified producer and its outputs to the request and seal the manifest.
    pub fn write_manifest<'a>(
        &self,
        mut manifest: StageManifest,
        outputs: impl IntoIterator<Item = &'a Path>,
        files: &mut BTreeMap<PathBuf, ManifestArtifact>,
        (kind, path): (&str, &Path),
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        fence.poll()?;
        manifest.input_artifacts = self.inputs.clone();
        manifest.output_artifacts.clear();
        for output in outputs.into_iter().filter(|output| *output != path) {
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
        files.insert(path.to_owned(), witness.clone());
        manifest.output_artifacts.push(witness);
        Ok(manifest.output_artifacts)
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
    fn checked_sealing_rejects_limits_and_cancellation_before_replacing_metadata() -> Result<()> {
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
        let base =
            ManifestArtifact::write_json_checked("MANIFEST", &path, &base, None, &Fence::never())?;
        let original = fs::read(&path)?;
        let outputs = vec![path.clone(), output];
        // Input cap refusal and a replacement that grows beyond the base size
        // must each preserve the previous valid JSON.
        for maximum in [original.len() as u64 - 1, original.len() as u64] {
            let error = plan
                .seal(&base, &outputs, Some(maximum), &Fence::never())
                .unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(Condition::ResourceRefused)
            );
            assert_eq!(fs::read(&path)?, original);
        }
        let probe = || {
            if fs::read_dir(temp.path())?.count() > 3 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = plan
            .seal(
                &base,
                &outputs,
                None,
                &Fence::with_interval(&probe, Duration::ZERO),
            )
            .unwrap_err();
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
        let sealed = plan.seal(&base, &outputs, None, &Fence::never())?;
        assert_eq!(sealed.len(), outputs.len());
        for file in sealed {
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
    #[test]
    fn producer_hdf5_witnesses_cannot_be_replaced_by_a_same_size_rewrite() -> Result<()> {
        for is_input in [false, true] {
            let root = tempfile::tempdir()?;
            let payload = root.path().join("matrix.h5");
            let path = root.path().join("manifest.json");
            fs::write(&payload, b"original numerical bytes")?;
            let witness = ManifestArtifact::snapshot("NATIVE_OUTPUT", &payload)?;
            let manifest = rnaa_storage::StageManifest {
                finished_at: String::new(),
                parameters: serde_json::json!({}),
                input_artifacts: if is_input {
                    vec![witness.clone()]
                } else {
                    vec![]
                },
                output_artifacts: if is_input { vec![] } else { vec![witness] },
                ..rnaa_storage::StageManifest::completed("corr", "project", String::new())
            };
            let base = ManifestArtifact::write_json_checked(
                "MANIFEST",
                &path,
                &manifest,
                None,
                &Fence::never(),
            )?;
            let before = fs::read(&path)?;
            let plan = AnalysisRequest {
                request: StageRequest::new("corr", 1, serde_json::json!({})),
                inputs: vec![],
                policy: None,
                observations: vec![],
            };
            let original = fs::read(&payload)?;
            let mut changed = original.clone();
            changed[0] ^= 1;
            fs::write(&payload, &changed)?;
            let error = plan
                .seal(
                    &base,
                    &[payload.clone(), path.clone()],
                    None,
                    &Fence::never(),
                )
                .unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(Condition::InputChanged)
            );
            assert_eq!(fs::read(&path)?, before);
            assert_eq!(fs::read(&payload)?, changed);
            fs::write(&payload, original)?;
            let mut changed_manifest = before;
            let pos = changed_manifest
                .windows(4)
                .position(|bytes| bytes == b"corr")
                .unwrap();
            changed_manifest[pos] = b'x';
            fs::write(&path, &changed_manifest)?;
            let error = plan
                .seal(&base, &[payload, path.clone()], None, &Fence::never())
                .unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(Condition::InputChanged)
            );
            assert_eq!(fs::read(&path)?, changed_manifest);
        }
        Ok(())
    }
}
