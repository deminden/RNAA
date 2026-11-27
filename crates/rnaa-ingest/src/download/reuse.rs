//! Scoped historical download selection and source authority observations.
use super::*;
use crate::http_transfer::Checkpoint;
use rnaa_storage::{ArtifactRecord, config::DownloadConfig, error::condition};

impl Attempt<'_> {
    pub(super) fn try_reuse(&self, fence: &Fence<'_>) -> Result<bool> {
        let Self {
            db,
            paths,
            config,
            run,
            ref request,
            ref digest,
            ..
        } = *self;
        let remotes = select_remote_files(run, config.download.prefer);
        for head in db.generation_candidates(
            OutputGroup::Download,
            "download",
            &run.run_accession,
            &[digest],
        )? {
            let pinned = head.paths(paths)?;
            let manifest_path = pinned.manifest_path("download", &run.run_accession);
            let attached = db.reattach_matching_generation(
                &head,
                fence,
                |candidate, checks| {
                    let Some(witness) = candidate
                        .files
                        .iter()
                        .find(|file| Path::new(&file.path) == manifest_path)
                    else {
                        return Ok(None);
                    };
                    if !manifest_path
                        .symlink_metadata()
                        .is_ok_and(|file| file.is_file())
                    {
                        return Ok(None);
                    }
                    let manifest = match witness.read_json_checked::<StageManifest>(checks) {
                        Err(error) if condition(&error) == Some(Condition::InputChanged) => {
                            return Ok(None);
                        }
                        result => result?,
                    };
                    let Some(manifest) = manifest else {
                        return Ok(None);
                    };
                    if manifest.schema_version != 1
                        || manifest.stage != "download"
                        || manifest.id != run.run_accession
                        || !manifest.records_request(request, digest)?
                        || manifest.output_artifacts.is_empty()
                        || manifest.output_artifacts.len() != remotes.len()
                    {
                        return Ok(None);
                    }
                    let evidence = verify_reuse_files(
                        &remotes,
                        &manifest,
                        (candidate.files, candidate.records, &head.generation_id),
                        &pinned.raw_run_dir(&run.run_accession),
                        &config.download,
                        !candidate.is_selected,
                        checks,
                    )?;
                    if evidence.is_some() {
                        self.verify_current(db, checks)?;
                    }
                    Ok(evidence)
                },
                |db, ReuseEvidence { bytes, validations }| {
                    self.verify_catalog(db)?;
                    self.complete(db, bytes, true)?;
                    db.append_event(
                        "download",
                        Some(&run.run_accession),
                        "download selected from verified history",
                        json!({
                            "generation_id": head.generation_id,
                            "request_sha256": digest,
                            "source_validations": validations,
                        }),
                    )
                },
            )?;
            if attached.is_some() {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

struct ReuseEvidence {
    bytes: u64,
    validations: Vec<serde_json::Value>,
}

fn verify_reuse_files(
    remotes: &[&RemoteFile],
    manifest: &StageManifest,
    inventory: (&[ManifestArtifact], &[ArtifactRecord], &str),
    raw_dir: &Path,
    config: &DownloadConfig,
    check_origin: bool,
    fence: &Fence<'_>,
) -> Result<Option<ReuseEvidence>> {
    #[derive(serde::Deserialize)]
    struct Receipts {
        http_sources: Vec<Checkpoint>,
    }
    let Ok(Receipts { http_sources }) = manifest.decode_parameters() else {
        return Ok(None);
    };
    if http_sources.len() != remotes.len() {
        return Ok(None);
    }
    let (sealed_files, records, generation_id) = inventory;
    let mut bytes = 0_u64;
    let mut validations = Vec::new();
    let mut used = std::collections::BTreeSet::new();
    for remote in remotes {
        let basename = sanitize_basename(&remote.basename);
        let Some(snapshot) = manifest.output_artifacts.iter().find(|file| {
            Path::new(&file.path)
                .file_name()
                .is_some_and(|name| name == basename.as_str())
        }) else {
            return Ok(None);
        };
        if !used.insert(&snapshot.path)
            || !Path::new(&snapshot.path).starts_with(raw_dir)
            || snapshot.kind != super::files::artifact_kind(remote).as_str()
        {
            return Ok(None);
        }
        // Check present registrations before probing an origin. The final
        // verification still authenticates every sealed payload byte.
        let path = Path::new(&snapshot.path);
        if !path.is_file()
            || !records
                .iter()
                .any(|record| record.matches_witness(snapshot))
            || !sealed_files
                .iter()
                .any(|file| file.same_file_identity(snapshot))
        {
            return Ok(None);
        }
        let Some(receipt) = http_sources
            .iter()
            .find(|receipt| receipt.matches_completed(remote, snapshot))
        else {
            return Ok(None);
        };
        if remote.md5.is_none() && check_origin {
            let Some(validation) = crate::http_transfer::validate_saved_version(
                remote, snapshot, receipt, config, fence,
            )?
            else {
                return Ok(None);
            };
            validations.push(validation);
        } else if remote.md5.is_some() {
            validations.push(json!({
                "kind": "publisher_md5",
                "url": remote.url,
                "md5": remote.md5,
                "sha256": snapshot.checksum,
                "bytes": snapshot.bytes,
            }));
        } else {
            validations.push(json!({
                "kind": "selected_snapshot",
                "generation_id": generation_id,
                "url": remote.url,
                "sha256": snapshot.checksum,
                "bytes": snapshot.bytes,
            }));
        }
        bytes = bytes
            .checked_add(snapshot.bytes)
            .context("download size overflow")?;
    }
    Ok(Some(ReuseEvidence { bytes, validations }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use md5::{Digest, Md5};

    #[test]
    fn publisher_reuse_checks_cache_bytes_and_sealed_source_receipt() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq");
        let body = b"@r\nACGT\n+\nIIII\n";
        fs::write(&path, body)?;
        let snapshot = ManifestArtifact::snapshot("FASTQ_SINGLE", &path)?;
        let md5 = hex::encode_upper(Md5::digest(body));
        let mut remote = RemoteFile {
            kind: RemoteFileKind::Fastq,
            basename: "reads.fastq".into(),
            url: "http://fixture.invalid/reads.fastq".into(),
            md5: Some(md5.clone()),
            bytes: Some(snapshot.bytes),
        };
        let records = [ArtifactRecord::local(
            "project",
            Some("RUN1"),
            ArtifactKind::FastqSingle,
            snapshot.clone(),
        )];
        let sealed = std::slice::from_ref(&snapshot);
        let mut manifest = StageManifest::completed("download", "RUN1", String::new());
        manifest.output_artifacts = sealed.to_vec();
        let check = |manifest: &StageManifest| {
            verify_reuse_files(
                &[&remote],
                manifest,
                (sealed, &records, "generation"),
                root.path(),
                &DownloadConfig::default(),
                true,
                &Fence::never(),
            )
        };
        assert!(check(&manifest)?.is_none());
        let receipt = Checkpoint::completed_fixture(&remote, &snapshot);
        manifest.parameters = json!({"http_sources":[receipt]});
        assert!(check(&manifest)?.is_some());
        manifest.parameters["http_sources"][0]["expected_md5"] = "0".repeat(32).into();
        assert!(check(&manifest)?.is_none());

        let verify_cache = |source: &RemoteFile| {
            super::super::files::verify_publisher_file(source, &path, &md5, &Fence::never())
        };
        let verified = verify_cache(&remote)?.context("valid cache rejected")?;
        use sha2::Sha256;
        assert_eq!(verified.checksum, hex::encode(Sha256::digest(body)));
        assert_eq!(verified.bytes, snapshot.bytes);
        remote.bytes = Some(snapshot.bytes + 1);
        assert!(verify_cache(&remote)?.is_none());
        remote.bytes = Some(snapshot.bytes);
        fs::write(&path, b"@r\nTGCA\n+\nIIII\n")?;
        assert!(verify_cache(&remote)?.is_none());
        Ok(())
    }
}
