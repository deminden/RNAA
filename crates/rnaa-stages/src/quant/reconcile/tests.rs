//! Policy/registration fixtures only: no native quantifier execution is inferred.
use super::*;
use anyhow::Context;
use rnaa_core::{
    ArtifactKind, LibraryLayout, RunState, fingerprint::StageRequest, util::write_json_pretty,
};

struct Fixture {
    _root: tempfile::TempDir,
    run: RunRecord,
    reference: ReferenceBundle,
    paths: ProjectPaths,
    config: ProjectConfig,
    manifest: StageManifest,
    path: std::path::PathBuf,
    raw: std::path::PathBuf,
    registered: Vec<VerifiedFile>,
}
fn digest(value: &serde_json::Value) -> Result<serde_json::Value> {
    Ok(serde_json::json!(
        serde_json::from_value::<StageRequest<serde_json::Value>>(value.clone())?.digest()?
    ))
}
impl Fixture {
    fn new() -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path().canonicalize()?);
        let mut config = ProjectConfig::default();
        config.quant.preprocess = false;
        let run = RunRecord {
            project_id: "fixture".into(),
            study_accession: "policy-fixture".into(),
            source_study_accession: None,
            run_accession: "R1".into(),
            sample_accession: None,
            experiment_accession: None,
            library_layout: LibraryLayout::Single,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: Default::default(),
            state: RunState::QuantDone,
            last_error: None,
            updated_at: "fixture".into(),
        };
        let raw = paths.root.join("reads.fastq");
        fs::write(&raw, b"@read\nACGT\n+\nIIII\n")?;
        let input = ManifestArtifact::snapshot("FASTQ_SINGLE", &raw)?;
        let index = paths.root.join("index");
        fs::write(
            &index,
            b"opaque reference-identity fixture; not a native index",
        )?;
        let reference = ReferenceBundle {
            id: "reference-fixture".into(),
            organism: "fixture".into(),
            ensembl_release: "fixture".into(),
            cdna_path: index.clone(),
            gtf_path: index.clone(),
            kallisto_index_path: index.clone(),
            tx2gene_path: index.clone(),
            gene_annotation_path: None,
            manifest_path: index,
        };
        let expected =
            super::super::quant_request(&run, &reference, &config, std::slice::from_ref(&input))?;
        let mut request = serde_json::to_value(expected)?;
        request["parameters"]
            .as_object_mut()
            .context("parameters missing")?
            .remove("payload_format");
        request["engines"]["dependency_lock"] = serde_json::json!("a".repeat(64));
        let out = paths.quant_run_dir(&run.run_accession, &config.quant.engine);
        fs::create_dir_all(&out)?;
        let mut outputs = Vec::new();
        for (kind, name, bytes) in [
            (
                "ABUNDANCE.H5",
                "abundance.h5",
                b"opaque historical HDF5 fixture".as_slice(),
            ),
            (
                "ABUNDANCE.TSV",
                "abundance.tsv",
                b"target_id\tlength\teff_length\test_counts\ttpm\nt1\t1000\t900\t1\t1000000\n"
                    .as_slice(),
            ),
            ("RUN_INFO.JSON", "run_info.json", b"{}".as_slice()),
        ] {
            fs::write(out.join(name), bytes)?;
            outputs.push(ManifestArtifact::snapshot(kind, &out.join(name))?);
        }
        let manifest = StageManifest {
            schema_version: 1,
            stage: "quant".into(),
            id: run.run_accession.clone(),
            started_at: "fixture".into(),
            finished_at: "fixture".into(),
            parameters: serde_json::json!({"engine":"kallistors", "engine_version":crate::engines::KALLISTORS,
                "request_sha256":digest(&request)?, "request":request}),
            tool_versions: BTreeMap::from([(
                "kallistors".into(),
                crate::engines::KALLISTORS.into(),
            )]),
            input_artifacts: vec![input.clone()],
            output_artifacts: outputs,
            notes: vec![
                "Policy/identity/registration fixture; no quantifier execution inferred".into(),
            ],
        };
        let path = out.join("rnaa_quant_manifest.json");
        write_json_pretty(&path, &manifest)?;
        let registered = vec![VerifiedFile {
            artifact_kind: ArtifactKind::FastqSingle,
            path: raw.clone(),
            checksum_type: input.checksum_type,
            checksum: input.checksum,
            bytes: input.bytes,
            integrity_source: "policy fixture".into(),
        }];
        Ok(Self {
            _root: root,
            run,
            reference,
            paths,
            config,
            manifest,
            path,
            raw,
            registered,
        })
    }
    fn readable(
        &self,
        manifest: &StageManifest,
        registered: &[VerifiedFile],
        retained: &[RetainedInput],
    ) -> Result<bool> {
        write_json_pretty(&self.path, manifest)?;
        Ok(readable_quant_artifacts_with_inputs(
            &self.run,
            &self.reference,
            &self.paths,
            &self.config,
            registered,
            retained,
            None,
        )?
        .is_some())
    }
}

#[test]
fn legacy_data_read_does_not_create_a_current_producer_cache_hit_or_rewrite_provenance()
-> Result<()> {
    let f = Fixture::new()?;
    let before = fs::read(&f.path)?;
    assert!(
        readable_quant_artifacts_with_inputs(
            &f.run,
            &f.reference,
            &f.paths,
            &f.config,
            &f.registered,
            &[],
            Some(&f.manifest.input_artifacts)
        )?
        .is_some()
    );
    assert!(
        reconcile_quant_artifacts_with_inputs(
            &f.run,
            &f.reference,
            &f.paths,
            &f.config,
            &f.registered,
            &[],
            Some(&f.manifest.input_artifacts)
        )?
        .is_none()
    );
    assert!(
        historical_quant_artifacts(
            &f.run,
            &f.reference,
            &f.paths,
            &f.config,
            &f.manifest.input_artifacts
        )?
        .is_none()
    );
    assert_eq!(fs::read(&f.path)?, before);
    let expected =
        super::super::quant_request(&f.run, &f.reference, &f.config, &f.manifest.input_artifacts)?;
    let saved = &f.manifest.parameters["request"];
    for (pointer, value) in [
        (
            "/parameters/single_fragment_length",
            serde_json::json!(991.0),
        ),
        ("/parameters/strand", serde_json::json!("reverse")),
        ("/parameters/preprocess", serde_json::json!(true)),
        (
            "/dependencies/reference_index",
            serde_json::json!("c".repeat(64)),
        ),
        ("/inputs/0/sha256", serde_json::json!("d".repeat(64))),
        ("/engines/kallistors", serde_json::json!("unknown-engine")),
        ("/engines/dependency_lock", serde_json::json!("not-a-lock")),
        ("/algorithm_version", serde_json::json!(99)),
    ] {
        let mut changed = saved.clone();
        *changed
            .pointer_mut(pointer)
            .context("fixture pointer missing")? = value;
        assert!(
            !legacy_read_request_matches(&changed, &digest(&changed)?, &expected)?,
            "accepted changed {pointer}"
        );
    }
    let mut changed = saved.clone();
    changed["parameters"]["unknown_count_option"] = serde_json::json!(true);
    assert!(!legacy_read_request_matches(
        &changed,
        &digest(&changed)?,
        &expected
    )?);
    changed = saved.clone();
    changed["parameters"]["single_fragment_length"] = serde_json::json!(991.0);
    assert!(!legacy_read_request_matches(
        &changed,
        &f.manifest.parameters["request_sha256"],
        &expected
    )?);
    Ok(())
}

#[test]
fn legacy_read_still_requires_current_physical_sources_complete_payloads_and_pruning_authority()
-> Result<()> {
    let f = Fixture::new()?;
    let raw = fs::read(&f.raw)?;
    fs::write(&f.raw, b"changed source")?;
    assert!(!f.readable(&f.manifest, &f.registered, &[])?);
    fs::write(&f.raw, &raw)?;
    let mut registered = f.registered.clone();
    registered.push(registered[0].clone());
    assert!(!f.readable(&f.manifest, &registered, &[])?);
    registered = f.registered.clone();
    registered[0].artifact_kind = ArtifactKind::FastqR1;
    assert!(!f.readable(&f.manifest, &registered, &[])?);
    fs::remove_file(&f.raw)?;
    assert!(!f.readable(&f.manifest, &[], &[])?);
    assert!(!f.readable(
        &f.manifest,
        &[],
        &[RetainedInput {
            generation_sha256: "0".repeat(64),
            artifact: f.manifest.input_artifacts[0].clone(),
        }]
    )?);
    fs::write(&f.raw, raw)?;
    let tsv = f
        .manifest
        .output_artifacts
        .iter()
        .find(|file| file.kind == "ABUNDANCE.TSV")
        .context("TSV missing")?;
    let bytes = fs::read(&tsv.path)?;
    fs::write(&tsv.path, b"changed abundance")?;
    assert!(!f.readable(&f.manifest, &f.registered, &[])?);
    fs::write(&tsv.path, bytes)?;
    assert!(f.readable(&f.manifest, &f.registered, &[])?);
    Ok(())
}

#[test]
fn unsupported_format_engine_and_current_hdf5_with_an_old_lock_cannot_use_legacy_read_rules()
-> Result<()> {
    let f = Fixture::new()?;
    for field in ["engine", "engine_version"] {
        let mut manifest = f.manifest.clone();
        manifest.parameters[field] = serde_json::json!("unsupported");
        assert!(!f.readable(&manifest, &f.registered, &[])?);
    }
    let mut manifest = f.manifest.clone();
    manifest
        .tool_versions
        .insert("kallistors".into(), "unsupported".into());
    assert!(!f.readable(&manifest, &f.registered, &[])?);
    manifest = f.manifest.clone();
    manifest.parameters["payload_format"] = serde_json::json!("unknown-format");
    assert!(!f.readable(&manifest, &f.registered, &[])?);
    manifest = f.manifest.clone();
    manifest.parameters["payload_format"] = serde_json::json!(rnaa_formats::quant_h5::FORMAT);
    manifest.parameters["request"]["parameters"]["payload_format"] =
        serde_json::json!(rnaa_formats::quant_h5::FORMAT);
    manifest.parameters["request_sha256"] = digest(&manifest.parameters["request"])?;
    manifest
        .output_artifacts
        .retain(|file| file.kind != "ABUNDANCE.TSV");
    assert!(!f.readable(&manifest, &f.registered, &[])?);
    assert!(f.readable(&f.manifest, &f.registered, &[])?);
    Ok(())
}
