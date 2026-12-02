use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::{
    EXPORT_CURRENT_CORRELATION, corr_residualized, fails_with_condition, printed_directory,
};
use crate::support::project::save_config;
use crate::support::tables::{assert_sha256, read_json};
use rnaa_storage::{
    ProjectConfig,
    error::Condition,
    metadata::ColumnType,
    util::{Sha256, file_checksum},
};
use std::fs;
use support::native::{AGES, CHANGED_AGES, TREATMENTS, success, write_age_samplesheet};

const CURRENT_SURVEY: &[&str] = &["survey", "--require-current"];

#[test]
fn survey_rejects_changed_correlation_covariates() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    crate::support::project::declare_metadata_column(&paths, "age", ColumnType::Numeric);
    write_age_samplesheet(&paths, TREATMENTS, AGES, None);
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    write_age_samplesheet(&paths, TREATMENTS, CHANGED_AGES, None);
    success(
        root,
        &corr_residualized("~ age + condition", "topvar:40", "edges:topk=5"),
    );
    support::native::configure_current_correlation(&paths, &db);
    fails_with_condition(root, &["survey"], Condition::InputChanged);
    assert!(
        !paths.exports_dir.exists() || fs::read_dir(&paths.exports_dir).unwrap().next().is_none()
    );
}

#[test]
fn survey_requires_matching_frozen_generations_and_summarizes_biological_samples() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize", "--design", "~ condition"]);
    success(
        root,
        &crate::support::commands::corr_unadjusted("topvar:40", "edges:topk=5"),
    );
    support::native::configure_current_correlation(&paths, &db);
    fails_with_condition(root, &["survey"], Condition::InvalidInput);

    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let corr_head = project_head(&db, rnaa_storage::generations::OutputGroup::Corr);
    let de_head = project_head(&db, rnaa_storage::generations::OutputGroup::De);
    let directory = printed_directory(
        root,
        &[
            "survey",
            "--stratify",
            "condition",
            "--require-current-admission",
        ],
        "survey",
    );
    let summary: serde_json::Value = read_json(directory.join("metadata_summary.json"));
    assert_eq!(summary["sample_count"], 8);
    assert_eq!(summary["gene_count"], 500);
    assert_eq!(summary["correlation_gene_count"], 40);
    assert_eq!(summary["stratification"]["column"], "condition");
    assert_eq!(summary["stratification"]["levels"]["A"], 4);
    assert_eq!(summary["stratification"]["levels"]["B"], 4);
    assert_eq!(summary["stratification"]["missing"], 0);
    let manifest: serde_json::Value = read_json(directory.join("survey-manifest.json"));
    assert_eq!(manifest["kind"], "survey");
    let execution = &manifest["execution_metrics"];
    assert!(execution["wall_ns"].as_u64().is_some_and(|ns| ns > 0));
    assert_eq!(
        execution["process_delta"]["phases"]["survey.summary"]["calls"],
        1
    );
    assert_sha256(&manifest["current_cohort_validation"]["membership_sha256"]);
    assert_eq!(
        manifest["current_admission_validation"]["full_freshness"],
        false
    );
    assert_eq!(manifest["generations"].as_array().unwrap().len(), 2);
    assert!(
        manifest["generations"]
            .as_array()
            .unwrap()
            .iter()
            .any(|head| head["generation_id"] == corr_head.generation_id)
    );
    assert_ne!(
        manifest["survey_compatibility"]["correlation_input_generation"],
        de_head.generation_id
    );
    success(root, CURRENT_SURVEY);
    assert!(
        manifest["files"]
            .as_array()
            .unwrap()
            .iter()
            .any(|entry| entry["output"] == "metadata_summary.json"
                && entry["output_sha256"]
                    == file_checksum::<Sha256>(&directory.join("metadata_summary.json")).unwrap())
    );
    assert!(directory.join("de/gene_counts.tsv").exists());
    assert!(directory.join("de/gene_norm_counts.tsv").exists());
    assert!(directory.join("de/vst.tsv").exists());
    assert!(directory.join("corr/edges_topk.tsv").exists());
    let prior = file_checksum::<Sha256>(&directory.join("survey-manifest.json")).unwrap();
    success(
        root,
        &crate::support::commands::corr_unadjusted("topvar:40", "dense"),
    );
    let dense_dir = printed_directory(root, &["survey"], "survey");
    let dense_summary: serde_json::Value = read_json(dense_dir.join("metadata_summary.json"));
    assert_eq!(dense_summary["correlation_dense_tables"], 1);
    let count = fs::read_dir(&paths.exports_dir).unwrap().count();
    fails_with_condition(
        root,
        &["survey", "--stratify", "missing-column"],
        Condition::InvalidInput,
    );
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), count);
    assert_eq!(
        file_checksum::<Sha256>(&directory.join("survey-manifest.json")).unwrap(),
        prior
    );
    let abundance = paths.quant_run_dir("RUN1").join("abundance.tsv");
    let text = fs::read_to_string(&abundance).unwrap();
    let changed = text.replacen("\t100\t", "\t101\t", 1);
    assert_ne!(text, changed);
    fs::write(&abundance, changed).unwrap();
    crate::support::project::declare_run_abundance(
        &db,
        "RUN1",
        abundance.parent().unwrap(),
        "revised survey test fixture",
    );
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    fails_with_condition(root, &["survey"], Condition::InputChanged);
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), count);
    assert_eq!(
        file_checksum::<Sha256>(&directory.join("survey-manifest.json")).unwrap(),
        prior
    );
}

#[test]
fn survey_accepts_real_module_and_enrichment_outputs() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let selected = root.join("genes.txt");
    crate::support::native::write_gene_list(&selected, 0..100);
    let gmt = root.join("pathways.gmt");
    fs::write(&gmt, crate::support::native::synthetic_pathways(50)).unwrap();
    let geneset = format!("genes:{}", selected.display());
    use crate::support::commands::{corr_unadjusted, module_options};
    let request = corr_unadjusted(&geneset, "edges:topk=5");
    let mut args = request.to_vec();
    args.extend(["--method", "pearson"]);
    args.extend(module_options(&gmt));
    success(root, &args);
    support::native::configure_current_correlation(&paths, &db);
    let directory = printed_directory(root, &["survey"], "survey");
    let summary: serde_json::Value = read_json(directory.join("metadata_summary.json"));
    assert!(summary["module_tables"].as_u64().unwrap() >= 3);
    assert!(summary["enrichment_tables"].as_u64().unwrap() >= 1);
    assert_eq!(summary["correlation_gene_count"], 100);
    success(root, CURRENT_SURVEY);
    success(root, EXPORT_CURRENT_CORRELATION);
    let original_gmt = fs::read(&gmt).unwrap();
    fs::write(&gmt, b"changed\tsynthetic\tG0001\tG0002\n").unwrap();
    fails_with_condition(root, CURRENT_SURVEY, Condition::InputChanged);
    fs::write(&gmt, original_gmt).unwrap();

    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    assert_eq!(
        config.corr.modules.as_ref().unwrap().gmt_path,
        gmt.canonicalize().unwrap()
    );
    let original_modules = config.corr.modules.clone();
    config.corr.modules.as_mut().unwrap().seed += 1;
    save_config(&paths, &db, &config);
    fails_with_condition(root, CURRENT_SURVEY, Condition::InputChanged);
    config.corr.modules = None;
    save_config(&paths, &db, &config);
    fails_with_condition(root, CURRENT_SURVEY, Condition::InputChanged);
    config.corr.modules = original_modules;
    config.save(&paths.config_path).unwrap();
    success(root, &["corr"]);
    success(root, CURRENT_SURVEY);
    config.corr.modules = None;
    config.save(&paths.config_path).unwrap();
    success(root, &corr_unadjusted(&geneset, "edges:topk=5"));
    assert!(
        ProjectConfig::load(&paths.config_path)
            .unwrap()
            .corr
            .modules
            .is_none()
    );
    success(root, CURRENT_SURVEY);
    assert!(directory.join("survey-manifest.json").exists());
}
