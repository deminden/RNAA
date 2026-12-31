//! The list of all files of a generation, which completes it.
use super::*;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Seal {
    pub(super) schema_version: u32,
    pub(crate) head: GenerationHead,
    pub(super) files: Vec<ManifestArtifact>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub(super) inputs: Vec<ManifestArtifact>,
    pub(super) lineage_version: u32,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub(super) dependencies: Vec<GenerationDependency>,
    /// Paths in `files` that were hashed on their way to the next stage and
    /// were never written.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub(super) streamed: Vec<String>,
}

impl Seal {
    pub(super) fn is_streamed(&self, path: &str) -> bool {
        self.streamed.iter().any(|streamed| streamed == path)
    }

    pub(super) fn proves_quant_manifest(&self, run: &str, digest: &str) -> bool {
        self.head.output_group == OutputGroup::Quant
            && self.head.subject == run
            && quant_manifest_digest(self) == Some(digest)
    }
}

pub(crate) struct PreparedSeal {
    pub(super) seal: Seal,
    pub(super) inventory_json: String,
    pub(super) scientific_request: Option<requests::SealedRequest>,
}

pub(super) fn valid_sha256(value: &str) -> bool {
    value.len() == 64 && value.bytes().all(|byte| byte.is_ascii_hexdigit())
}

pub(super) fn quant_manifest_digest(seal: &Seal) -> Option<&str> {
    seal.files
        .iter()
        .find(|file| {
            Path::new(&file.path)
                .file_name()
                .is_some_and(|name| name == "rnaa_quant_manifest.json")
        })
        .map(|file| file.checksum.as_str())
}

impl Generation {
    /// Verify complete required output coverage, then flush every payload file and
    /// directory before recording the sealed inventory. The seal is outside payload
    /// so it never includes a digest of itself.
    pub fn seal(&mut self, required: &[PathBuf], request: &str) -> Result<()> {
        self.seal_with_inputs(required, request, &[])
    }

    pub(crate) fn prepare_request_seal<P: Serialize>(
        &mut self,
        request: &crate::fingerprint::StageRequest<P>,
        inputs: &[ManifestArtifact],
        records: &[ArtifactRecord],
        required: Option<&[PathBuf]>,
        defer_digests: bool,
        fence: &Fence<'_>,
    ) -> Result<PreparedSeal> {
        let expected: Vec<_> = records.iter().map(ManifestArtifact::from).collect();
        fence.poll()?;
        self.db.check_job()?;
        if request.stage != self.head.stage {
            bail!("scientific request stage differs from its generation");
        }
        let request = requests::SealedRequest::prepare(
            request,
            self.db
                .inspection_limits
                .map(|limits| limits.max_json_bytes),
            &self.db.ownership_fence(Some(fence)),
        )?;
        let mut seal = self.prepare_seal(
            required,
            &request.digest,
            inputs,
            &expected,
            defer_digests,
            fence,
        )?;
        seal.scientific_request = Some(request);
        Ok(seal)
    }

    pub fn seal_with_inputs(
        &mut self,
        required: &[PathBuf],
        request: &str,
        inputs: &[ManifestArtifact],
    ) -> Result<()> {
        let fence = &Fence::never();
        let seal = self.prepare_seal(Some(required), request, inputs, &[], false, fence)?;
        self.install_seal(seal, fence)
    }

    pub(super) fn prepare_seal(
        &mut self,
        required: Option<&[PathBuf]>,
        request: &str,
        inputs: &[ManifestArtifact],
        expected: &[ManifestArtifact],
        defer_digests: bool,
        fence: &Fence<'_>,
    ) -> Result<PreparedSeal> {
        let db = self.db.clone();
        let checks = db.ownership_fence(Some(fence));
        checks.poll()?;
        let payload = &self.head.payload_path;
        let in_payload = |input: &ManifestArtifact| input.path().starts_with(payload);
        if !defer_digests {
            db.require_inputs_current(
                inputs.iter().filter(|input| !in_payload(input)),
                &[],
                "before sealing",
                &checks,
            )?;
        }
        let streamed = |file: &ManifestArtifact| {
            self.streamed
                .iter()
                .any(|streamed| streamed.path == file.path)
        };
        let mut files = inventory::collect_payload(
            payload,
            inventory::InventoryMode::Seal {
                directory: &self.payload_directory,
                defer_digests,
            },
            db.inspection_limits,
            expected.iter().filter(|file| !streamed(file)),
            &checks,
        )?;
        if !self.streamed.is_empty() {
            if files.iter().any(streamed) {
                bail!("streamed reads also exist as files");
            }
            files.extend(
                self.streamed
                    .iter()
                    .map(|file| file.with_kind("GENERATION_FILE")),
            );
            files.sort_by(|a, b| a.path.cmp(&b.path));
        }
        if !defer_digests {
            db.require_inputs_current(
                inputs.iter().filter(|input| in_payload(input)),
                &files,
                "before sealing",
                &checks,
            )?;
        }
        let mut explicit = required.unwrap_or_default().iter().map(PathBuf::as_path);
        let mut registered = expected.iter().map(|file| Path::new(&file.path));
        let required: &mut dyn Iterator<Item = &Path> = if required.is_some() {
            &mut explicit
        } else {
            &mut registered
        };
        let mut required = required.peekable();
        if files.is_empty() || required.peek().is_none() {
            bail!("cannot publish an empty generation");
        }
        for path in required {
            checks.poll()?;
            if !inventory::has_nonempty_output(&files, path, &checks)? {
                bail!(
                    "required output missing from generation: {}",
                    path.display()
                );
            }
        }
        self.head.request_sha256 = request.into();
        let seal = Seal {
            schema_version: 1,
            head: self.head.clone(),
            files,
            inputs: inputs.to_vec(),
            lineage_version: 1,
            dependencies: self
                .db
                .resolve_generation_dependencies(inputs, &self.head.payload_path)?,
            streamed: self.streamed.iter().map(|file| file.path.clone()).collect(),
        };
        let maximum = db.inspection_limits.map(|limits| limits.max_json_bytes);
        let inventory_json = serialize_json_checked(&seal, maximum, &checks)?;
        Ok(PreparedSeal {
            seal,
            inventory_json,
            scientific_request: None,
        })
    }

    pub(super) fn write_seal_file(&self, seal: &PreparedSeal, fence: &Fence<'_>) -> Result<()> {
        let checks = self.db.ownership_fence(Some(fence));
        let root = self
            .head
            .payload_path
            .parent()
            .context("generation has no directory")?;
        // The catalog inventory has already been encoded under the JSON limit.
        publish_file(
            &root.join("seal.json"),
            |staged| {
                for chunk in seal.inventory_json.as_bytes().chunks(64 * 1024) {
                    checks.poll()?;
                    staged.write_all(chunk)?;
                }
                Ok(())
            },
            &checks,
        )?;
        // The payload, the seal and their directories were written in order.
        // One full sync of the volume makes all of them durable before the
        // catalog, which can be on another volume, records the seal.
        #[cfg(not(unix))]
        fs::File::open(root)?.sync_all()?;
        let store = root.parent().context("generation store has no root")?;
        crate::filesystem::sync_ordered(&fs::File::open(store)?)?;
        sync_parent(store)?;
        checks.check_now()
    }

    pub(crate) fn install_seal(&mut self, seal: PreparedSeal, fence: &Fence<'_>) -> Result<()> {
        self.write_seal_file(&seal, fence)?;
        self.mark_sealed(&self.db, &seal)?;
        self.seal = Some(seal);
        Ok(())
    }

    pub(super) fn mark_sealed(&self, db: &Database, seal: &PreparedSeal) -> Result<()> {
        let request = &seal.seal.head.request_sha256;
        db.write(|connection| {
            let expected: Option<String> = connection.query_row("SELECT request_sha256 FROM job_attempts WHERE attempt_id = ?1", params![self.head.attempt_id], |row| row.get(0))?;
            if expected.as_ref() != Some(request) { bail!("generation does not match the attempt's frozen request"); }
            let changed = connection.execute("UPDATE artifact_generations SET state = 'SEALED', request_sha256 = ?1, inventory_json = ?2
                WHERE generation_id = ?3 AND state = 'BUILDING'", params![request, seal.inventory_json, self.head.generation_id])?;
            if changed != 1 { bail!("generation is no longer building"); }
            Ok(())
        })
    }
}
