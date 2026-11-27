//! Scalar catalog/document sizes and complete local/global fallback promises.
use super::*;
use rnaa_storage::{
    ProjectConfig,
    generations::{GenerationMetadataPlan, PublicationPayloadPlan},
};

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Plan {
    pub(super) metadata: GenerationMetadataPlan,
    payload: PublicationPayloadPlan,
    pub(super) views: Option<views::Views>,
    placement: Placement,
}
#[derive(Debug, PartialEq, Eq)]
struct Placement {
    catalog: Option<PathBuf>,
    disk: Option<Option<PathBuf>>,
}
impl Placement {
    fn capture(db: &Database, paths: &ProjectPaths) -> Result<Self> {
        let config: ProjectConfig = db.catalog_config()?;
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
        outputs: &[ManifestArtifact],
        shared: bool,
        authority: &PublicationAuthority<'_>,
    ) -> Result<Self> {
        authority.poll()?;
        let contract = Contract::new(generation.head().output_group)?;
        let witnesses = rnaa_storage::generations::PayloadWitnesses::Estimate(outputs);
        let payload = generation.publication_payload_plan(witnesses, authority.fence)?;
        if payload.files != outputs.len() as u64 {
            bail!("payload publication contains unexpected or missing files");
        }
        let documents = outputs
            .iter()
            .filter(|file| {
                file.kind == ArtifactKind::Manifest.as_str()
                    || file.kind == ArtifactKind::PreprocessReport.as_str()
            })
            .try_fold(0_u64, |n, file| -> Result<u64> {
                n.checked_add(fs::metadata(&file.path)?.len())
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
        let metadata = match (contract.group, generation.head().run_accession()) {
            (OutputGroup::Download, Some(run)) => db.download_publication_metadata_plan(run),
            (_, Some(run)) => db.run_publication_metadata_plan(run),
            (_, None) => db.publication_metadata_plan(),
        }?;
        let metadata = if contract.group == OutputGroup::Download {
            // The inventory and registrations are decoded or constructed.
            // The already-written download manifest is streamed for its digest.
            // Leave the complete JSON and disk allowance in place.
            let decoded = payload.catalog_metadata_bytes(0)?;
            metadata.with_publication_documents(decoded, additional - decoded)?
        } else {
            metadata.with_additional_metadata(additional)?
        };
        let metadata = match paths.config_path.symlink_metadata() {
            Ok(m) if m.is_file() && !m.file_type().is_symlink() => {
                metadata.with_config_file(&paths.config_path)?
            }
            Ok(_) => bail!("payload configuration must be a regular file"),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => metadata,
            Err(e) => return Err(e.into()),
        };
        let views = shared
            .then(|| views::Views::capture(contract, outputs, authority))
            .transpose()?
            .filter(|v| !v.is_empty());
        Ok(Self {
            metadata,
            payload,
            views,
            placement: Placement::capture(db, paths)?,
        })
    }
    pub(super) fn same_payload(&self, other: &Self) -> bool {
        self.payload == other.payload
            && self.views == other.views
            && self.placement == other.placement
    }
    pub(super) fn covers(&self, current: &Self) -> bool {
        self.metadata.memory_bytes >= current.metadata.memory_bytes
            && self.metadata.limits.max_json_bytes >= current.metadata.limits.max_json_bytes
    }
}
