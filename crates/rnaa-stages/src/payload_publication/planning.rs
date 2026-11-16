//! Scalar catalog/document sizes and complete local/global fallback promises.
use super::*;
use rnaa_core::generations::{GenerationMetadataPlan, PublicationPayloadPlan};

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Plan {
    pub(super) metadata: GenerationMetadataPlan,
    pub(super) source_metadata: Option<GenerationMetadataPlan>,
    payload: PublicationPayloadPlan,
    pub(super) views: Option<views::Views>,
    pub(super) local_bytes: u64,
    placement: Placement,
}
#[derive(Debug, PartialEq, Eq)]
struct Placement {
    catalog: Option<PathBuf>,
    disk: Option<Option<PathBuf>>,
}
impl Placement {
    fn capture(db: &Database, paths: &ProjectPaths) -> Result<Self> {
        let config: ProjectConfig = serde_json::from_str(&db.project()?.config_json)?;
        let catalog = SharedStore::configured_root(&config.storage.shared_root, &paths.root);
        let disk = match paths.config_path.symlink_metadata() {
            Ok(m) => {
                if !m.is_file() || m.file_type().is_symlink() {
                    bail!("payload configuration must be a regular file");
                }
                let config = ProjectConfig::load(&paths.config_path)?;
                Some(SharedStore::configured_root(
                    &config.storage.shared_root,
                    &paths.root,
                ))
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
            Err(e) => return Err(e.into()),
        };
        Ok(Self { catalog, disk })
    }
}
impl Plan {
    pub(super) fn capture(
        db: &Database,
        generation: &Generation,
        paths: &ProjectPaths,
        outputs: &[(ArtifactKind, PathBuf)],
        shared: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        check()?;
        let payload = generation.publication_payload_plan()?;
        let contract = Contract::new(generation.head().output_group)?;
        contract.validate_outputs(outputs)?;
        if outputs.iter().any(|(_, path)| {
            !path.starts_with(&generation.head().payload_path)
                || path
                    .components()
                    .any(|c| matches!(c, std::path::Component::ParentDir))
        }) {
            bail!("payload publication cannot name external paths");
        }
        if payload.files != outputs.len() as u64 {
            bail!("payload publication contains unexpected or missing files");
        }
        let documents = outputs
            .iter()
            .filter(|(kind, _)| {
                matches!(
                    kind,
                    ArtifactKind::Manifest | ArtifactKind::PreprocessReport
                )
            })
            .try_fold(0_u64, |n, (_, path)| -> Result<u64> {
                n.checked_add(fs::metadata(path)?.len())
                    .context("payload document estimate overflow")
            })?;
        let additional = payload
            .encoded_bytes
            .checked_mul(16)
            .and_then(|n| {
                n.checked_add(if contract.group == OutputGroup::Refs {
                    1024 * 1024
                } else {
                    64 * 1024
                })
            })
            .and_then(|n| documents.checked_mul(4).and_then(|m| n.checked_add(m)))
            .context("payload publication metadata overflow")?;
        let metadata = db
            .publication_metadata_plan()?
            .with_additional_metadata(additional)?;
        let metadata = match paths.config_path.symlink_metadata() {
            Ok(m) if m.is_file() && !m.file_type().is_symlink() => {
                metadata.with_config_file(&paths.config_path)?
            }
            Ok(_) => bail!("payload configuration must be a regular file"),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => metadata,
            Err(e) => return Err(e.into()),
        };
        let source_metadata = if contract.group == OutputGroup::Preprocess {
            Some(
                db.run_generation_metadata_plan(&generation.head().subject)?
                    .with_additional_metadata(64 * 1024)?
                    .with_config_file(&paths.config_path)?,
            )
        } else {
            None
        };
        let views = shared
            .then(|| views::Views::capture_for(contract.group, outputs, check))
            .transpose()?
            .filter(|v| !v.is_empty());
        let local_bytes = metadata
            .limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .and_then(|n| n.checked_add(views.as_ref().map_or(0, |v| v.local_bytes)))
            .context("payload publication disk overflow")?;
        Ok(Self {
            metadata,
            source_metadata,
            payload,
            views,
            local_bytes,
            placement: Placement::capture(db, paths)?,
        })
    }
    pub(super) fn same_payload(&self, other: &Self) -> bool {
        self.payload == other.payload
            && self.views == other.views
            && self.placement == other.placement
    }
    pub(super) fn request(
        &self,
        project: &Path,
        shared: Option<&locations::Location>,
    ) -> Result<ResourceRequest> {
        let mut disks = vec![DiskRequest {
            path: project.into(),
            bytes: self.local_bytes,
        }];
        if let (Some(root), Some(views)) = (shared, &self.views) {
            disks.push(DiskRequest {
                path: root.path().into(),
                bytes: views.shared_bytes,
            });
        }
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: self
                .metadata
                .memory_bytes
                .checked_add(self.source_metadata.map_or(0, |p| p.memory_bytes))
                .and_then(|n| n.checked_add(self.views.as_ref().map_or(0, |v| v.memory_bytes)))
                .context("payload publication memory overflow")?,
            disks,
        })
    }
}
