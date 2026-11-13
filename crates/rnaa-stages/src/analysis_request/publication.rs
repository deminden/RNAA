//! Cancellable analysis witnesses and atomic streamed metadata publication.
use super::*;
use anyhow::bail;
use rnaa_core::util::write_json_pretty_checked;
use std::io::BufReader;

#[derive(Serialize)]
struct Descriptor<'a, P> {
    schema_version: u32,
    request_sha256: String,
    request: &'a StageRequest<P>,
    input_witnesses: &'a [ManifestArtifact],
    configuration_observation: &'a Option<super::policy::ObservedConfig>,
}

impl<P: Serialize> AnalysisRequest<P> {
    /// Count the borrowed descriptor during fixed-buffer publication planning.
    /// The digest is always 64 hexadecimal bytes; computing it can wait until
    /// the complete metadata working set has been admitted.
    pub fn publication_metadata_bytes(&self, check: &impl Fn() -> Result<()>) -> Result<u64> {
        rnaa_core::util::json_size_checked(&self.descriptor("0".repeat(64)), check)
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
    pub fn seal(&self, path: &Path, outputs: &[PathBuf]) -> Result<()> {
        self.seal_checked(path, outputs, None, &|| Ok(()))
    }

    /// An optional cap applies separately to the consumed base manifest and the
    /// replacement JSON. It does not replace the caller's memory/disk admission.
    pub fn seal_checked(
        &self,
        path: &Path,
        outputs: &[PathBuf],
        max_json_bytes: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        self.verify_inputs_checked(check)?;
        let bytes = fs::metadata(path)?.len();
        if max_json_bytes.is_some_and(|maximum| bytes > maximum) {
            bail!("analysis manifest exceeds its admitted encoded-byte limit");
        }
        let witness =
            ManifestArtifact::snapshot_exact_checked("ANALYSIS_MANIFEST", path, bytes, check)?;
        let mut reader = BufReader::with_capacity(64 * 1024, witness.reader_checked(check)?);
        let mut manifest: StageManifest = serde_json::from_reader(&mut reader)?;
        reader.into_inner().finish()?;
        // Preserve the producer's existing HDF5 witnesses before replacing
        // manifest metadata. A same-size numerical rewrite must not become a
        // newly authoritative output just because publication snapshots it.
        for expected in manifest
            .output_artifacts
            .iter()
            .chain(&manifest.input_artifacts)
        {
            let output = Path::new(&expected.path);
            if output
                .extension()
                .is_some_and(|extension| extension == "h5")
                && outputs.iter().any(|path| path == output)
                && !expected.matches_file_checked(check)?
            {
                bail!(
                    "analysis producer payload changed before sealing: {}",
                    output.display()
                );
            }
        }
        manifest.input_artifacts = self.inputs.clone();
        manifest.output_artifacts = outputs
            .iter()
            .filter(|output| output.as_path() != path)
            .map(|output| ManifestArtifact::snapshot_checked("ANALYSIS_OUTPUT", output, check))
            .collect::<Result<_>>()?;
        check()?;
        manifest.parameters["request_sha256"] = serde_json::to_value(self.request.digest()?)?;
        manifest.parameters["request"] = serde_json::to_value(&self.request)?;
        manifest.parameters["configuration_observation"] = self.configuration_observation()?;
        write_json_pretty_checked(path, &manifest, max_json_bytes, check)
    }

    pub fn write_descriptor(&self, path: &Path) -> Result<()> {
        self.write_descriptor_checked(path, None, &|| Ok(()))
    }

    pub fn write_descriptor_checked(
        &self,
        path: &Path,
        max_json_bytes: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        check()?;
        // Borrow the request and witnesses rather than cloning them into a
        // second serde_json::Value tree just to write the descriptor.
        let descriptor = self.descriptor(self.request.digest()?);
        write_json_pretty_checked(path, &descriptor, max_json_bytes, check)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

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
            request: StageRequest {
                schema_version: 1,
                stage: "corr".into(),
                algorithm_version: 2,
                engines: BTreeMap::new(),
                parameters: true,
                inputs: vec![InputIdentity::from(&input)],
                dependencies: BTreeMap::new(),
            },
            inputs: vec![input],
            policy: None,
            observations: vec![],
        };
        let base = StageManifest {
            schema_version: 1,
            stage: "corr".into(),
            id: "project".into(),
            started_at: String::new(),
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            tool_versions: BTreeMap::new(),
            input_artifacts: vec![],
            output_artifacts: vec![],
            notes: vec![],
        };
        rnaa_core::util::write_json_pretty(&path, &base)?;
        let original = fs::read(&path)?;
        let outputs = vec![path.clone(), output];
        // Input cap refusal and a replacement that grows beyond the base size
        // must each preserve the previous valid JSON.
        for maximum in [original.len() as u64 - 1, original.len() as u64] {
            assert!(
                plan.seal_checked(&path, &outputs, Some(maximum), &|| Ok(()))
                    .is_err()
            );
            assert_eq!(fs::read(&path)?, original);
        }
        let calls = Cell::new(0);
        let error = plan
            .seal_checked(&path, &outputs, None, &|| {
                calls.set(calls.get() + 1);
                if calls.get() == 12 {
                    bail!("cancelled while witnessing outputs");
                }
                Ok(())
            })
            .unwrap_err();
        assert!(format!("{error:#}").contains("cancelled while witnessing outputs"));
        assert_eq!(fs::read(&path)?, original);
        assert_eq!(fs::read_dir(temp.path())?.count(), 3);
        fs::write(&descriptor, "old")?;
        assert!(
            plan.write_descriptor_checked(&descriptor, Some(1), &|| Ok(()))
                .is_err()
        );
        assert_eq!(fs::read(&descriptor)?, b"old");
        plan.seal_checked(&path, &outputs, None, &|| Ok(()))?;
        plan.write_descriptor_checked(&descriptor, None, &|| Ok(()))?;
        let written: serde_json::Value = serde_json::from_slice(&fs::read(&descriptor)?)?;
        assert_eq!(
            plan.publication_metadata_bytes(&|| Ok(()))?,
            serde_json::to_vec(&written)?.len() as u64
        );
        assert!(plan.matches(&path, "corr", "project", &outputs)?);
        assert!(plan.matches_descriptor(&descriptor)?);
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
            let manifest = rnaa_core::StageManifest {
                schema_version: 1,
                stage: "corr".into(),
                id: "project".into(),
                started_at: String::new(),
                finished_at: String::new(),
                parameters: serde_json::json!({}),
                tool_versions: Default::default(),
                input_artifacts: if is_input {
                    vec![witness.clone()]
                } else {
                    vec![]
                },
                output_artifacts: if is_input { vec![] } else { vec![witness] },
                notes: vec![],
            };
            write_json_pretty_checked(&path, &manifest, None, &|| Ok(()))?;
            let before = fs::read(&path)?;
            let plan = AnalysisRequest {
                request: StageRequest {
                    schema_version: 1,
                    stage: "corr".into(),
                    algorithm_version: 1,
                    engines: BTreeMap::new(),
                    parameters: serde_json::json!({}),
                    inputs: vec![],
                    dependencies: BTreeMap::new(),
                },
                inputs: vec![],
                policy: None,
                observations: vec![],
            };
            let mut changed = fs::read(&payload)?;
            changed[0] ^= 1;
            fs::write(&payload, &changed)?;
            let error = plan
                .seal_checked(&path, &[payload.clone(), path.clone()], None, &|| Ok(()))
                .unwrap_err();
            assert!(format!("{error:#}").contains("producer payload changed before sealing"));
            assert_eq!(fs::read(&path)?, before);
            assert_eq!(fs::read(&payload)?, changed);
        }
        Ok(())
    }
}
