//! Semantic request identities and explicit evidence for intentionally removed inputs.
use crate::{
    Fence,
    manifest::ManifestArtifact,
    util::{HashingWriter, json_compact_encoding_checked, serialize_json_checked},
};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::BTreeMap;
use std::io::{BufWriter, sink};

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InputIdentity {
    pub role: String,
    pub name: String,
    pub sha256: String,
    pub bytes: u64,
}

impl InputIdentity {
    /// Identify a reference input by its declared role across different file names.
    pub fn from_role(artifact: &ManifestArtifact) -> Self {
        Self {
            role: artifact.kind.clone(),
            name: artifact.kind.clone(),
            sha256: artifact.checksum.clone(),
            bytes: artifact.bytes,
        }
    }

    pub fn sorted<'a>(artifacts: impl IntoIterator<Item = &'a ManifestArtifact>) -> Vec<Self> {
        let mut inputs: Vec<_> = artifacts.into_iter().map(Self::from).collect();
        inputs.sort_unstable();
        inputs
    }

    /// Check the ordered artifact list from which a request was built.
    pub fn matches_artifacts(identities: &[Self], artifacts: &[ManifestArtifact]) -> bool {
        identities.len() == artifacts.len()
            && identities
                .iter()
                .zip(artifacts)
                .all(|(identity, artifact)| {
                    identity.role == artifact.kind
                        && identity.name == artifact_name(artifact)
                        && identity.sha256 == artifact.checksum
                        && identity.bytes == artifact.bytes
                })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StageRequest<P> {
    pub schema_version: u32,
    pub stage: String,
    pub algorithm_version: u32,
    pub engines: BTreeMap<String, String>,
    pub parameters: P,
    pub inputs: Vec<InputIdentity>,
    pub dependencies: BTreeMap<String, String>,
}

impl<P> StageRequest<P> {
    pub fn new(stage: impl Into<String>, algorithm_version: u32, parameters: P) -> Self {
        Self {
            schema_version: 1,
            stage: stage.into(),
            algorithm_version,
            parameters,
            engines: BTreeMap::new(),
            inputs: Vec::new(),
            dependencies: BTreeMap::new(),
        }
    }

    pub fn with_engines(mut self, engines: BTreeMap<String, String>) -> Self {
        self.engines = engines;
        self
    }

    pub fn with_inputs(mut self, inputs: Vec<InputIdentity>) -> Self {
        self.inputs = inputs;
        self
    }

    pub fn with_dependencies(mut self, dependencies: BTreeMap<String, String>) -> Self {
        self.dependencies = dependencies;
        self
    }
}

// Match StageRequest's serialized fields and order. Borrow the inputs so the
// canonical ordering doesn't copy each role, name, or digest.
#[derive(Serialize)]
struct SortedRequest<'a, P> {
    schema_version: u32,
    stage: &'a str,
    algorithm_version: u32,
    engines: &'a BTreeMap<String, String>,
    parameters: P,
    inputs: Vec<&'a InputIdentity>,
    dependencies: &'a BTreeMap<String, String>,
}

impl<P: Serialize> StageRequest<P> {
    /// Sort inputs without deduplicating: two identical lanes still contain twice
    /// the reads. Paths and execution resources are provenance, not semantic inputs.
    pub fn digest(&self) -> Result<String> {
        let request = serde_json::to_value(self.sorted(&self.parameters))?;
        let mut encoded = BufWriter::new(HashingWriter::new(sink()));
        serde_json::to_writer(&mut encoded, &request)?;
        let writer = encoded.into_inner().map_err(|error| error.into_error())?;
        Ok(writer.finish().1.sha256)
    }

    pub(crate) fn sort_inputs_and_hash(&mut self, fence: &Fence<'_>) -> Result<(String, String)> {
        self.inputs.sort_unstable();
        checked_digests(&mut serde_json::to_value(self)?, fence)
    }

    pub(crate) fn encode_for_catalog(
        &self,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<(String, String, String)> {
        let mut sorted = self.sorted(Value::Null);
        let mut canonical = serde_json::to_value(&sorted)?;
        canonical["parameters"] = serde_json::to_value(&self.parameters)?;
        let (digest, policy) = checked_digests(&mut canonical, fence)?;
        // The catalog keeps the envelope's field order and canonical parameters.
        sorted.parameters = canonical["parameters"].take();
        Ok((
            digest,
            policy,
            serialize_json_checked(&sorted, maximum, fence)?,
        ))
    }

    fn sorted<Q>(&self, parameters: Q) -> SortedRequest<'_, Q> {
        let mut inputs: Vec<_> = self.inputs.iter().collect();
        inputs.sort_unstable();
        SortedRequest {
            schema_version: self.schema_version,
            stage: &self.stage,
            algorithm_version: self.algorithm_version,
            engines: &self.engines,
            parameters,
            inputs,
            dependencies: &self.dependencies,
        }
    }
}

fn checked_digests(value: &mut Value, fence: &Fence<'_>) -> Result<(String, String)> {
    let request = json_compact_encoding_checked(value, None, fence)?.sha256;
    value["inputs"] = Value::Array(Vec::new());
    let policy = json_compact_encoding_checked(value, None, fence)?.sha256;
    Ok((request, policy))
}

impl From<&ManifestArtifact> for InputIdentity {
    fn from(artifact: &ManifestArtifact) -> Self {
        Self {
            role: artifact.kind.clone(),
            name: artifact_name(artifact).into(),
            sha256: artifact.checksum.clone(),
            bytes: artifact.bytes,
        }
    }
}

fn artifact_name(artifact: &ManifestArtifact) -> &str {
    artifact
        .path()
        .file_name()
        .and_then(std::ffi::OsStr::to_str)
        .unwrap_or_default()
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RetainedInput {
    pub generation_sha256: String,
    pub artifact: ManifestArtifact,
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fingerprints_preserve_multiplicity_and_ignore_execution_location_and_order() -> Result<()> {
        let file = |path: &str| {
            ManifestArtifact::from_sha256(
                "FASTQ_R1",
                std::path::Path::new(path),
                "a".repeat(64),
                100,
            )
        };
        let a = InputIdentity::from(&file("/project/a.fastq"));
        assert_eq!(a, InputIdentity::from(&file("/another/project/a.fastq")));
        let mut request = StageRequest::new("quant", 1, true).with_inputs(vec![a.clone()]);
        let single = request.digest()?;
        request.inputs.push(a.clone());
        assert_ne!(request.digest()?, single);
        let mut b = request.inputs[0].clone();
        b.name = "b.fastq".into();
        request.inputs.push(b);
        let before = request.digest()?;
        request.inputs.reverse();
        assert_eq!(request.digest()?, before);
        request.dependencies.insert("index".into(), "new".into());
        assert_ne!(request.digest()?, before);
        let smaller = InputIdentity { bytes: 9, ..a };
        request.inputs.push(smaller);
        assert_eq!(
            request.digest()?,
            "895091a3b30f3e2d916b94dc0549d3c77e239f9fbf58b60ead35bdc5bdf1df89"
        );
        let (full, policy) = request.sort_inputs_and_hash(&Fence::never())?;
        assert_eq!(full, request.digest()?);
        request.inputs.clear();
        assert_eq!(policy, request.digest()?);
        Ok(())
    }
}
