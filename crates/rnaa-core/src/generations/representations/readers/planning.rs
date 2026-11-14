//! A small non-authorizing choice can be fingerprinted, dropped and rebuilt
//! across resource waits; no live project/blob pin is serialized into it.
use super::*;
use crate::resources::DiskRequest;

/// Bounded wait state with no scientific rows, decoded descriptor, project pin
/// or blob pin. It grants no publication or repair authority.
pub struct RepresentationReadWait {
    root: PathBuf,
    sha: String,
}
impl RepresentationReadWait {
    pub(super) fn new(plan: &RepresentationReadPlan) -> Result<Self> {
        Ok(Self {
            root: plan
                .shared_root
                .clone()
                .context("busy representation has no shared root")?,
            sha: plan.physical.checksum.clone(),
        })
    }
    pub fn request(&self) -> ResourceRequest {
        ResourceRequest {
            cpu_threads: 0,
            memory_bytes: 512 * 1024,
            disks: vec![],
        }
    }
    pub fn available(&self, check: &impl Fn() -> Result<()>) -> Result<bool> {
        check()?;
        crate::shared_store::representation_readers::available(&self.root, &self.sha)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct RepresentationReadPlan {
    schema_version: u32,
    generation_id: String,
    operation_id: String,
    local_descriptor_sha256: String,
    shared_descriptor: Option<(String, String)>,
    original: ManifestArtifact,
    physical: ManifestArtifact,
    kind: ConversionKind,
    annotated: bool,
    rows: u64,
    columns: u64,
    semantic_sha256: String,
    shared_root: Option<PathBuf>,
    project: PathBuf,
    scratch: PathBuf,
    devices: [u64; 3],
}
impl RepresentationReadPlan {
    pub(super) fn capture(
        local: &catalog::Association,
        shared: Option<&sharing::Association>,
    ) -> Result<Self> {
        let converted = &local.descriptor.conversion;
        let root = shared
            .filter(|s| s.state == "COMMITTED")
            .map(|s| s.descriptor.shared_root().to_path_buf());
        let physical = if let Some(root) = &root {
            let sha = &converted.derived.checksum;
            ManifestArtifact {
                path: root
                    .join("blobs/sha256")
                    .join(&sha[..2])
                    .join(&sha[2..4])
                    .join(sha)
                    .display()
                    .to_string(),
                ..converted.derived.clone()
            }
        } else {
            converted.derived.clone()
        };
        let project = local
            .descriptor
            .source
            .head
            .payload_path
            .parent()
            .and_then(Path::parent)
            .and_then(Path::parent)
            .context("representation project namespace missing")?
            .to_path_buf();
        let scratch = fs::canonicalize(std::env::temp_dir())?;
        let devices = [
            device(&project)?,
            device(&scratch)?,
            root.as_ref().map(|p| device(p)).transpose()?.unwrap_or(0),
        ];
        Ok(Self {
            schema_version: 1,
            generation_id: local.descriptor.source.head.generation_id.clone(),
            operation_id: local.descriptor.operation_id.clone(),
            local_descriptor_sha256: local.digest.clone(),
            shared_descriptor: shared.map(|s| (s.digest.clone(), s.state.clone())),
            original: converted.source.clone(),
            physical,
            kind: converted.kind,
            annotated: converted.annotated,
            rows: converted.rows,
            columns: converted.columns,
            semantic_sha256: converted.semantic_sha256.clone(),
            shared_root: root,
            project,
            scratch,
            devices,
        })
    }
    pub fn generation_id(&self) -> &str {
        &self.generation_id
    }
    pub fn operation_id(&self) -> &str {
        &self.operation_id
    }
    pub fn semantic_sha256(&self) -> &str {
        &self.semantic_sha256
    }
    pub fn shared_root(&self) -> Option<&Path> {
        self.shared_root.as_deref()
    }
    pub fn shared_state(&self) -> Option<&str> {
        self.shared_descriptor
            .as_ref()
            .map(|(_, state)| state.as_str())
    }
    pub fn original(&self) -> &ManifestArtifact {
        &self.original
    }
    pub fn physical(&self) -> &ManifestArtifact {
        &self.physical
    }
    pub fn kind(&self) -> ConversionKind {
        self.kind
    }
    pub fn annotated(&self) -> bool {
        self.annotated
    }
    pub fn rows(&self) -> u64 {
        self.rows
    }
    pub fn columns(&self) -> u64 {
        self.columns
    }
    pub fn provenance(&self) -> serde_json::Value {
        serde_json::json!({"schema_version":1,"operation_id":self.operation_id,"local_descriptor_sha256":self.local_descriptor_sha256,"shared_descriptor_sha256":self.shared_descriptor.as_ref().map(|(digest,_)|digest),"shared_state":self.shared_descriptor.as_ref().map(|(_,state)|state),"format_contract":"rnaa-retained-text-to-hdf5-v1","kind":self.kind,"annotated":self.annotated,"semantic_sha256":self.semantic_sha256,"physical":self.physical})
    }
    pub fn pin_request(&self) -> ResourceRequest {
        let mut disks = vec![DiskRequest {
            path: self.project.clone(),
            bytes: 64 * 1024,
        }];
        disks.extend(self.shared_root.as_ref().map(|p| DiskRequest {
            path: p.clone(),
            bytes: 64 * 1024,
        }));
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 0,
            disks,
        }
    }
    pub fn private_copy_directory(&self) -> &Path {
        &self.scratch
    }
    pub fn validate_private_file(&self, file: &std::fs::File) -> Result<()> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if file.metadata()?.dev() != self.devices[1] {
                bail!("representation private copy changed filesystem after admission");
            }
        }
        #[cfg(not(unix))]
        {
            let _ = file;
            bail!("representation readers require a qualified Unix filesystem");
        }
        Ok(())
    }
    pub fn validate_locations(&self) -> Result<()> {
        if fs::canonicalize(&self.project)? != self.project
            || fs::canonicalize(&self.scratch)? != self.scratch
            || self
                .shared_root
                .as_ref()
                .is_some_and(|p| fs::canonicalize(p).is_ok_and(|current| &current != p))
        {
            bail!("representation reader destination was redirected after admission");
        }
        if self.devices
            != [
                device(&self.project)?,
                device(&self.scratch)?,
                self.shared_root
                    .as_ref()
                    .map(|p| device(p))
                    .transpose()?
                    .unwrap_or(0),
            ]
        {
            bail!("representation reader destinations changed filesystem after admission");
        }
        Ok(())
    }
}
fn device(path: &Path) -> Result<u64> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok(path.metadata()?.dev())
    }
    #[cfg(not(unix))]
    {
        let _ = path;
        bail!("representation readers require a qualified Unix filesystem");
    }
}
