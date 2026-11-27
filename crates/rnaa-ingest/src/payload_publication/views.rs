//! Acquire every distinct blob before replacing any payload file.
use super::*;
use rnaa_storage::shared_store::ViewBudget;
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
struct Source {
    file: ManifestArtifact,
    identity: locations::Identity,
}
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(crate) struct Views {
    files: Vec<Source>,
    group: OutputGroup,
    pub budget: ViewBudget,
}
impl Views {
    pub fn is_empty(&self) -> bool {
        self.files.is_empty()
    }

    pub(super) fn contains(&self, path: &Path) -> bool {
        self.files
            .iter()
            .any(|source| Path::new(&source.file.path) == path)
    }
    pub(super) fn capture(
        contract: Contract,
        outputs: &[ManifestArtifact],
        authority: &PublicationAuthority<'_>,
    ) -> Result<Self> {
        let mut files = Vec::new();
        for file in outputs.iter().filter(|file| contract.shares(file)) {
            authority.poll()?;
            let path = Path::new(&file.path);
            let identity = locations::identity(path, false)?;
            let metadata = path.symlink_metadata()?;
            if !metadata.is_file() || metadata.len() != file.bytes {
                bail!("payload view changed type or size: {}", path.display());
            }
            if locations::identity(path, false)? != identity {
                bail!("payload replaced during view planning");
            }
            if file.bytes == 0 && contract.group == OutputGroup::Preprocess {
                continue;
            }
            files.push(Source {
                file: file.clone(),
                identity,
            });
        }
        files.sort_by(|a, b| {
            (&a.file.checksum, &a.file.path).cmp(&(&b.file.checksum, &b.file.path))
        });
        let budget = authority.with_read_fence(|fence| {
            let encoded = rnaa_storage::util::json_size_checked(&files, fence)?;
            ViewBudget::estimate(files.iter().map(|source| &source.file), encoded, fence)
        })?;
        Ok(Self {
            files,
            group: contract.group,
            budget,
        })
    }
    pub(super) fn validate_files(&self, authority: &PublicationAuthority<'_>) -> Result<()> {
        Self::validate_sources(&self.files, authority)
    }

    fn validate_sources(files: &[Source], authority: &PublicationAuthority<'_>) -> Result<()> {
        for source in files {
            authority.poll()?;
            if locations::identity(Path::new(&source.file.path), false)? != source.identity
                || !authority.with_read_fence(|fence| source.file.matches_file_checked(fence))?
            {
                return Err(Condition::InputChanged
                    .with_message("payload view input changed after planning"));
            }
        }
        Ok(())
    }
    /// Busy drops all exclusions. No local file has been replaced at that point.
    pub fn prepare(
        &self,
        db: &Database,
        store: &SharedStore,
        work: &ResourceReservation,
        records: &mut [ArtifactRecord],
        authority: &PublicationAuthority<'_>,
        before_lock: &impl Fn() -> Result<()>,
    ) -> Result<Option<PreparedViews>> {
        self.budget.validate(db, store, work)?;
        let files = self
            .files
            .iter()
            .map(|source| source.file.clone())
            .collect::<Vec<_>>();
        before_lock()?;
        let Some(blobs) =
            authority.with_read_fence(|fence| store.try_prepare_batch(db, &files, fence))?
        else {
            return Ok(None);
        };
        // The first materialization checks its own target before replacement.
        // Check every later target now so the full group is covered before
        // the first rename.
        Self::validate_sources(&self.files[1..], authority)?;
        let mut methods = BTreeMap::new();
        for (source, blob) in self.files.iter().zip(&blobs) {
            let file = &source.file;
            let record = records
                .iter_mut()
                .find(|r| r.path == file.path)
                .context("payload view registration missing")?;
            if record.kind.as_str() != file.kind {
                bail!("payload view registration differs from produced bytes");
            }
            if locations::identity(Path::new(&file.path), false)? != source.identity {
                bail!("payload view source replaced before publication");
            }
            let method = authority
                .with_read_fence(|fence| blob.publish_record(record, Some(work), fence))?;
            authority.poll()?;
            methods.insert(&file.path, method);
        }
        let contract = Contract::new(self.group)?;
        let events = contract.events();
        db.append_event(
            contract.stage(),
            work.snapshot().owner.run_accession.as_deref(),
            events.views,
            json!({"model":events.view_model,"files":self.files.len(),"methods":methods}),
        )?;
        Ok(Some(PreparedViews::new(blobs)))
    }
}
