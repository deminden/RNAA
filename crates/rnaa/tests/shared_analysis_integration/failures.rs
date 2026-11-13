use super::*;
#[test]
fn changed_scientific_inputs_and_settings_require_a_fresh_analysis() {
    use rnaa_core::traits::ReferenceManager;
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let producer_root = root.join("producer");
    let (_, producer_db) = project(&producer_root, &store, "producer");
    success(&producer_root, &["normalize"]);
    let original = head(&producer_db);
    for changed in ["design", "model_values", "count_mode", "abundance"] {
        let consumer_root = root.join(changed);
        let (paths, db) = project(&consumer_root, &store, "consumer");
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        match changed {
            "design" => config.deseq2.design = "~ 1".into(),
            "model_values" => {
                let sheet = fs::read_to_string(paths.samplesheet_path()).unwrap();
                fs::write(
                    paths.samplesheet_path(),
                    sheet
                        .replace("RUN1\tA\t", "RUN1\tB\t")
                        .replace("RUN5\tB\t", "RUN5\tA\t"),
                )
                .unwrap();
            }
            "count_mode" => {
                config.deseq2.counts_from_abundance =
                    if config.deseq2.counts_from_abundance == "no" {
                        "scaledTPM"
                    } else {
                        "no"
                    }
                    .into();
            }
            "abundance" => {
                let dir = paths.quant_run_dir("RUN1", "kallistors");
                let abundance = dir.join("abundance.tsv");
                let text = fs::read_to_string(&abundance).unwrap();
                let mut lines = text.lines();
                let header = lines.next().unwrap();
                let first = lines.next().unwrap();
                let mut fields = first.split('\t').map(str::to_owned).collect::<Vec<_>>();
                fields[3] = (fields[3].parse::<f64>().unwrap() + 10.0).to_string();
                fs::write(
                    &abundance,
                    format!(
                        "{header}\n{}\n{}\n",
                        fields.join("\t"),
                        lines.collect::<Vec<_>>().join("\n")
                    ),
                )
                .unwrap();
                let reference = rnaa_stages::refs::EnsemblReferenceManager::new()
                    .unwrap()
                    .ensure_reference(&paths, &db, &config)
                    .unwrap();
                rnaa_stages::quant::declare_external_quant(
                    "RUN1",
                    &dir,
                    &reference,
                    "changed declared abundance input",
                )
                .unwrap();
            }
            _ => unreachable!(),
        }
        config.save(&paths.config_path).unwrap();
        success(&consumer_root, &["normalize"]);
        assert_ne!(
            head(&db).request_sha256,
            original.request_sha256,
            "{changed}"
        );
        assert_ne!(
            manifest(&paths, &db)["parameters"]["execution"],
            "shared_result_reuse",
            "changed {changed} must not adopt the original fit"
        );
        assert!(
            db.verify_generation(OutputGroup::De, db.project_id())
                .unwrap()
        );
    }
    assert_eq!(head(&producer_db), original);
}

#[test]
fn invalid_newer_candidates_fall_back_to_healthy_sources_then_native_computation() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("a");
    let br = root.join("b");
    let cr = root.join("c");
    let dr = root.join("d");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    success(&ar, &["normalize"]);
    let original = head(&adb);
    let a_file = a
        .with_generation_heads(&adb)
        .unwrap()
        .de_project_dir(adb.project_id())
        .join("vst.h5");
    let expected = compute_sha256(&a_file).unwrap();
    success(&br, &["normalize"]);
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    let b_file = b
        .with_generation_heads(&bdb)
        .unwrap()
        .de_project_dir(bdb.project_id())
        .join("vst.h5");
    support::shared_analysis::make_writable(&b_file);
    fs::write(&b_file, b"corrupt newer candidate").unwrap();
    let (c, cdb) = project(&cr, &store, "third");
    success(&cr, &["normalize"]);
    assert_eq!(
        manifest(&c, &cdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        original.generation_id
    );
    assert_eq!(fs::read(&b_file).unwrap(), b"corrupt newer candidate");
    let c_file = c
        .with_generation_heads(&cdb)
        .unwrap()
        .de_project_dir(cdb.project_id())
        .join("vst.h5");
    support::shared_analysis::make_writable(&a_file);
    fs::write(&a_file, b"corrupt older candidate").unwrap();
    support::shared_analysis::make_writable(&c_file);
    fs::write(&c_file, b"corrupt newest candidate").unwrap();
    let (d, ddb) = project(&dr, &store, "fourth");
    success(&dr, &["normalize"]);
    assert_ne!(
        manifest(&d, &ddb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    let output = d
        .with_generation_heads(&ddb)
        .unwrap()
        .de_project_dir(ddb.project_id())
        .join("vst.h5");
    assert_eq!(compute_sha256(&output).unwrap(), expected);
    assert_eq!(fs::read(&a_file).unwrap(), b"corrupt older candidate");
    assert_eq!(fs::read(&c_file).unwrap(), b"corrupt newest candidate");
}
#[test]
fn failed_shared_analysis_commit_preserves_previous_head_and_retry_releases_claims() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("a");
    let br = root.join("b");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    success(&ar, &["normalize"]);
    let producer = head(&adb);
    success(&br, &["normalize", "--design", "~ 1"]);
    let previous = head(&bdb);
    let old = b
        .with_generation_heads(&bdb)
        .unwrap()
        .de_project_dir(bdb.project_id())
        .join("vst.h5");
    let checksum = compute_sha256(&old).unwrap();
    let connection = rusqlite::Connection::open(bdb.path()).unwrap();
    connection.execute_batch("CREATE TRIGGER reject_shared_analysis BEFORE INSERT ON artifacts WHEN NEW.kind='VST' BEGIN SELECT RAISE(ABORT,'injected analysis registration failure'); END;").unwrap();
    let failed = command(&br, &["normalize", "--design", "~ condition"]);
    assert!(!failed.status.success());
    assert_eq!(head(&bdb), previous);
    assert_eq!(compute_sha256(&old).unwrap(), checksum);
    assert_eq!(head(&adb), producer);
    assert!(
        rnaa_core::resources::ResourcePool::open(&root.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
    connection
        .execute_batch("DROP TRIGGER reject_shared_analysis")
        .unwrap();
    success(&br, &["normalize"]);
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        producer.generation_id
    );
    assert!(
        bdb.verify_generation(OutputGroup::De, bdb.project_id())
            .unwrap()
    );
    assert_eq!(manifest(&a, &adb)["id"], adb.project_id());
    assert!(
        rnaa_core::resources::ResourcePool::open(&root.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
}
