//! Simulated historical storage over actual current native quantification values.
//! This is not evidence of executing a historical published RNAA executable.
use anyhow::{Context, Result};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact, ProjectPaths, RunState,
    StageManifest,
    fingerprint::StageRequest,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    util::{now_rfc3339, write_json_pretty},
};
use rnaa_stages::abundance_source::AbundanceSource;
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

pub fn install(db: &Database, paths: &ProjectPaths) -> Result<Vec<GenerationHead>> {
    let mut heads = Vec::new();
    for run in db.list_runs()? {
        let old = db
            .generation_head(OutputGroup::Quant, &run.run_accession)?
            .context("native quant missing")?;
        assert!(db.verify_generation_head(&old)?);
        let old_dir = old
            .paths(paths)?
            .quant_run_dir(&run.run_accession, "kallistors");
        let mut manifest: StageManifest =
            serde_json::from_slice(&fs::read(old_dir.join("rnaa_quant_manifest.json"))?)?;
        let mut value = manifest.parameters["request"].clone();
        value["parameters"]
            .as_object_mut()
            .context("parameters missing")?
            .remove("payload_format");
        value["engines"]["dependency_lock"] = serde_json::json!("a".repeat(64));
        let request: StageRequest<serde_json::Value> = serde_json::from_value(value)?;
        let mut lease = JobLease::try_acquire(
            db,
            rnaa_core::jobs::JobStage::Quant,
            Some(&run.run_accession),
            &[run.state],
        )?
        .context("fixture lease missing")?;
        let owned = lease.database();
        owned.set_job_request(&request.digest()?)?;
        let mut generation = Generation::begin(&owned, OutputGroup::Quant, "quant")?;
        let output = generation
            .paths(paths)?
            .quant_run_dir(&run.run_accession, "kallistors");
        fs::create_dir_all(&output)?;
        fs::copy(old_dir.join("abundance.h5"), output.join("abundance.h5"))?;
        fs::copy(old_dir.join("run_info.json"), output.join("run_info.json"))?;
        let hdf = ManifestArtifact::snapshot("NATIVE_COUNTS", &old_dir.join("abundance.h5"))?;
        let mut table = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(output.join("abundance.tsv"))?;
        table.write_record(["target_id", "length", "eff_length", "est_counts", "tpm"])?;
        AbundanceSource::Original(&hdf).visit(&|| Ok(()), |row| {
            table.write_record([
                row.target_id,
                row.length.to_string(),
                row.eff_length.to_string(),
                row.est_counts.to_string(),
                row.tpm.to_string(),
            ])?;
            Ok(())
        })?;
        table.flush()?;
        drop(table);
        manifest
            .parameters
            .as_object_mut()
            .context("manifest parameters missing")?
            .remove("payload_format");
        manifest.parameters["request"] = serde_json::to_value(&request)?;
        manifest.parameters["request_sha256"] = serde_json::json!(request.digest()?);
        manifest.parameters["controlled_legacy_storage_fixture"] = serde_json::json!(true);
        manifest.notes.push("Simulated historical storage over genuine current native values; no old executable or old dependency lock execution inferred".into());
        let definitions = [
            (ArtifactKind::QuantAbundanceH5, "abundance.h5"),
            (ArtifactKind::QuantAbundanceTsv, "abundance.tsv"),
            (ArtifactKind::QuantRunInfo, "run_info.json"),
        ];
        manifest.output_artifacts = definitions
            .iter()
            .map(|(kind, name)| ManifestArtifact::snapshot(kind.as_str(), &output.join(name)))
            .collect::<Result<_>>()?;
        let manifest_path = output.join("rnaa_quant_manifest.json");
        write_json_pretty(&manifest_path, &manifest)?;
        let mut records = Vec::new();
        let mut required = Vec::new();
        for (kind, path) in definitions
            .iter()
            .map(|(kind, name)| (*kind, output.join(name)))
            .chain(std::iter::once((ArtifactKind::Manifest, manifest_path)))
        {
            let witness = ManifestArtifact::snapshot(kind.as_str(), &path)?;
            records.push(ArtifactRecord {
                project_id: db.project_id().into(),
                run_accession: Some(run.run_accession.clone()),
                kind,
                path: witness.path,
                blob_id: None,
                shared_path: None,
                checksum_type: witness.checksum_type,
                checksum: witness.checksum,
                bytes: witness.bytes,
                created_at: now_rfc3339(),
            });
            required.push(path);
        }
        generation.seal_request(&required, &request, &manifest.input_artifacts)?;
        generation.commit(&records, |db| {
            db.set_run_state(&run.run_accession, RunState::QuantDone, None)
        })?;
        heads.push(old);
        heads.push(generation.head().clone());
        lease.finish(JobOutcome::Succeeded, None)?;
    }
    Ok(heads)
}

pub fn original_files(heads: &[GenerationHead]) -> Result<BTreeMap<PathBuf, String>> {
    fn visit(path: &Path, files: &mut BTreeMap<PathBuf, String>) -> Result<()> {
        for entry in fs::read_dir(path)? {
            let entry = entry?;
            if entry.file_type()?.is_dir() {
                visit(&entry.path(), files)?;
            } else {
                assert!(entry.file_type()?.is_file());
                files.insert(
                    entry.path(),
                    rnaa_core::util::compute_sha256(&entry.path())?,
                );
            }
        }
        Ok(())
    }
    let mut files = BTreeMap::new();
    for head in heads {
        visit(&head.payload_path, &mut files)?;
        let seal = head
            .payload_path
            .parent()
            .context("generation parent missing")?
            .join("seal.json");
        files.insert(seal.clone(), rnaa_core::util::compute_sha256(&seal)?);
    }
    Ok(files)
}
