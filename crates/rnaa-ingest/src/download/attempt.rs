//! One attempt to fetch and publish the files of a run.
use super::*;

pub(super) struct Attempt<'a> {
    pub(super) db: &'a Database,
    pub(super) paths: &'a ProjectPaths,
    pub(super) config: &'a ProjectConfig,
    pub(super) run: &'a RunRecord,
    pub(super) remotes: Vec<&'a RemoteFile>,
    pub(super) request: DownloadRequest<'a>,
    pub(super) digest: String,
    pub(super) observation: DownloadObservation,
}

impl<'a> Attempt<'a> {
    pub(super) fn capture(
        db: &'a Database,
        paths: &'a ProjectPaths,
        config: &'a ProjectConfig,
        run: &'a RunRecord,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let preference = config.download.prefer;
        // Preserve the catalog's transfer order for resumable multifile downloads.
        let remotes = select_remote_files(run, preference);
        let request = DownloadOptions::request(run.library_layout, preference, remotes.clone());
        let digest = request.digest()?;
        db.set_job_request(&digest)?;
        Ok(Self {
            db,
            paths,
            config,
            run,
            remotes,
            request,
            digest,
            observation: observe_download(db, fence)?,
        })
    }

    pub(super) fn download_files(
        &self,
        transfer: &Path,
        admission: &ExecutionResources,
        connections: &Arc<Connections>,
        fence: &Fence<'_>,
    ) -> Result<Vec<CachedFile>> {
        let remotes = &self.remotes;
        if remotes.is_empty() {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "no downloadable files resolved for {}",
                self.run.run_accession
            )));
        }
        let mut names = std::collections::BTreeSet::new();
        for remote in remotes {
            if matches!(remote.basename.as_str(), "" | "." | "..")
                || !names.insert(sanitize_basename(&remote.basename))
            {
                return Err(Condition::InvalidInput
                    .with_message("download basenames are empty or collide after sanitizing"));
            }
            if let Some(md5) = &remote.md5
                && (md5.len() != 32 || !md5.bytes().all(|byte| byte.is_ascii_hexdigit()))
            {
                return Err(Condition::InvalidInput.with_message("invalid authoritative MD5"));
            }
        }
        let layout = self.run.library_layout;
        if remotes.iter().any(|file| file.kind.is_fastq()) && !complete_fastq_group(layout, remotes)
        {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "download selection is not a complete FASTQ group for {layout} layout{}",
                joined_hint(self.run)
            )));
        }
        let raw = transfer.join("raw");
        remotes
            .iter()
            .map(|remote| {
                fence.poll()?;
                // Each file has its own directory so checkpoint names cannot collide.
                let basename = sanitize_basename(&remote.basename);
                let target = raw.join(&basename).join(basename);
                verify_existing_or_download(
                    remote,
                    &target,
                    &target.with_added_extension("part"),
                    &self.paths.generations_dir,
                    (&self.config.download, connections),
                    admission,
                    fence,
                )
            })
            .collect()
    }

    pub(super) fn verify_request(&self, db: &Database) -> Result<()> {
        let latest = db
            .get_run_for_ingest(&self.run.run_accession)?
            .ok_or_else(|| Condition::InputChanged.with_message("download run disappeared"))?;
        if !same_source_request(self.run, &latest, self.config.download.prefer) {
            return Err(Condition::InputChanged
                .with_message("download source metadata changed during transfer"));
        }
        Ok(())
    }

    pub(super) fn verify_current(&self, db: &Database, fence: &Fence<'_>) -> Result<()> {
        self.observation.verify_current(db, fence)?;
        self.verify_request(db)
    }

    pub(super) fn verify_catalog(&self, db: &Database) -> Result<()> {
        self.observation.verify_catalog(db)?;
        self.verify_request(db)
    }

    /// Keep what the reads showed about a layout that came from the number of files.
    pub(super) fn record_reads(&self, db: &Database, change: Option<&LayoutChange>) -> Result<()> {
        if change.is_none() || change == self.run.layout_change() {
            return Ok(());
        }
        let mut files = self.run.remote_files.clone();
        for file in &mut files {
            file.layout_change = change.cloned();
        }
        db.set_remote_files(&self.run.run_accession, &files)
    }

    pub(super) fn complete(&self, db: &Database, bytes: u64, reused: bool) -> Result<()> {
        let files = &self.request.parameters.files;
        let state = match files.as_slice() {
            [file] if artifact_kind(file) == ArtifactKind::Sra => RunState::ExtractPending,
            _ => RunState::Verified,
        };
        let run = &self.run.run_accession;
        db.set_run_state(run, state, None)?;
        db.append_event(
            "download",
            Some(run),
            "download verified",
            json!({"files":files.len(),"bytes":bytes,"reused":reused}),
        )
    }
}
