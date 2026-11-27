use super::*;
#[test]
fn changed_scientific_inputs_and_settings_require_a_fresh_analysis() {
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
                use rnaa_storage::config::CountMode;
                config.deseq2.counts_from_abundance =
                    if config.deseq2.counts_from_abundance == CountMode::No {
                        CountMode::ScaledTpm
                    } else {
                        CountMode::No
                    };
            }
            "abundance" => {
                let dir = paths.quant_run_dir("RUN1");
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
                crate::support::project::declare_run_abundance(
                    &db,
                    "RUN1",
                    &dir,
                    "changed declared abundance input",
                );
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
    support::shared_analysis::assert_corrupt_history_fallback(
        OutputGroup::De,
        &["normalize"],
        support::catalog::published_vst,
        |paths, db| compute_sha256(&support::catalog::published_vst(paths, db)).unwrap(),
    );
}
#[test]
fn failed_shared_analysis_commit_preserves_previous_head_and_retry_releases_claims() {
    support::shared_analysis::assert_publication_retry(
        OutputGroup::De,
        &["normalize"],
        &["normalize", "--design", "~ 1"],
        &["normalize", "--design", "~ condition"],
        ArtifactKind::Vst,
        "vst.h5",
    );
}
