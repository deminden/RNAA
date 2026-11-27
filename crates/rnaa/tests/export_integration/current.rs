use super::*;
use crate::support::catalog::project_head;
use crate::support::catalog::published_paths;
use crate::support::commands::{
    corr_on_matrix, corr_residualized, corr_unadjusted, fails_with_condition,
};
use crate::support::project::{save_config, select_initial_cohort};
use crate::support::tables::assert_sha256;
use rnaa_storage::{error::Condition, generations::OutputGroup};

struct CheckedExport<'a> {
    root: &'a Path,
    flag: &'static str,
}

impl CheckedExport<'_> {
    fn export(&self, selection: &str) -> PathBuf {
        exported(self.root, &["export", "--what", selection, self.flag])
    }

    fn reject(&self, selection: &str) {
        fails_with_condition(
            self.root,
            &["export", "--what", selection, self.flag],
            Condition::InputChanged,
        );
    }

    fn survey_succeeds(&self) -> bool {
        command(self.root, &["survey", self.flag]).status.success()
    }

    fn manifest(&self, selection: &str) -> (PathBuf, serde_json::Value) {
        let path = self.export(selection);
        let manifest = support::tables::read_json(path.join("export-manifest.json"));
        (path, manifest)
    }
}

#[test]
fn optional_current_cohort_check_rejects_old_results_without_claiming_full_freshness() {
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    let checked = CheckedExport {
        root,
        flag: "--require-current-cohort",
    };
    let (current, manifest) = checked.manifest("all");
    assert_sha256(&manifest["current_cohort_validation"]["membership_sha256"]);
    assert_eq!(
        manifest["current_cohort_validation"]["full_freshness"],
        false
    );
    assert!(
        manifest["selection"]
            .as_str()
            .unwrap()
            .contains("current scientific settings are not revalidated")
    );
    let retained = compute_sha256(&current.join("export-manifest.json")).unwrap();
    let config_bytes = fs::read(&paths.config_path).unwrap();
    let mut changed_config = ProjectConfig::load(&paths.config_path).unwrap();
    changed_config.resolver.fields.push("fixture_extra".into());
    changed_config.save(&paths.config_path).unwrap();
    checked.reject("counts");
    fs::write(&paths.config_path, config_bytes).unwrap();
    let mut annotated = db.get_run("RUN1").unwrap().unwrap();
    annotated
        .metadata
        .insert("operational_note".into(), "not a membership change".into());
    db.upsert_run(&annotated).unwrap();
    assert!(checked.export("counts").exists());
    select_initial_cohort(&db, &["RUN1", "RUN8"]);
    let count = fs::read_dir(&paths.exports_dir).unwrap().count();
    checked.reject("all");
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), count);
    assert_eq!(
        compute_sha256(&current.join("export-manifest.json")).unwrap(),
        retained
    );
    let frozen = exported(root, &["export", "--what", "counts"]);
    assert!(frozen.join("de/gene_counts.tsv").exists());
    success(root, &["normalize"]);
    checked.reject("all");
    let updated = checked.export("counts");
    assert!(updated.join("de/gene_counts.tsv").exists());
}

#[test]
fn current_admission_check_rejects_changed_counts_reference_and_qc_without_refreshing_them() {
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    let checked = CheckedExport {
        root,
        flag: "--require-current-admission",
    };
    let (_, manifest) = checked.manifest("all");
    assert_eq!(
        manifest["current_admission_validation"]["full_freshness"],
        false
    );
    assert_sha256(&manifest["current_admission_validation"]["eligibility_sha256"]);
    assert_sha256(&manifest["current_admission_validation"]["reference_sha256"]);
    assert_eq!(
        manifest["current_cohort_validation"]["full_freshness"],
        false
    );
    let count = fs::read_dir(&paths.exports_dir).unwrap().count();
    let abundance = paths
        .for_quant_run(&db, "RUN1")
        .unwrap()
        .quant_run_dir("RUN1")
        .join("abundance.tsv");
    let original = fs::read(&abundance).unwrap();
    let mut changed = original.clone();
    changed.push(b'\n');
    fs::write(&abundance, changed).unwrap();
    checked.reject("all");
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), count);
    let cohort_only = exported(
        root,
        &["export", "--what", "counts", "--require-current-cohort"],
    );
    assert!(cohort_only.exists());
    fs::write(&abundance, original).unwrap();

    let config = ProjectConfig::load(&paths.config_path).unwrap();
    let cdna = PathBuf::from(&config.refs.custom_cdna);
    let original_reference = fs::read(&cdna).unwrap();
    let mut modified_reference = original_reference.clone();
    modified_reference.push(0);
    fs::write(&cdna, modified_reference).unwrap();
    checked.reject("counts");
    fs::write(&cdna, original_reference).unwrap();

    let prior = serde_json::to_value(db.eligibility("RUN1").unwrap()).unwrap();
    let original_config = fs::read(&paths.config_path).unwrap();
    let mut changed_config = config;
    changed_config.quant.preprocess = true;
    changed_config.save(&paths.config_path).unwrap();
    checked.reject("counts");
    assert_eq!(
        serde_json::to_value(db.eligibility("RUN1").unwrap()).unwrap(),
        prior
    );
    fs::write(&paths.config_path, original_config).unwrap();
    assert!(checked.export("counts").exists());
}

#[test]
fn current_design_check_uses_only_model_metadata_and_keeps_its_scope_explicit() {
    use rnaa_storage::metadata::ColumnType;
    use support::native::{AGES, CHANGED_AGES, TREATMENTS, write_age_samplesheet};
    let (temp, paths, db) = support::native::temporary_project();
    let root = temp.path();
    let checked = CheckedExport {
        root,
        flag: "--require-current-design",
    };
    let config =
        crate::support::project::declare_metadata_column(&paths, "age", ColumnType::Numeric);
    db.set_project_config(&config).unwrap();
    write_age_samplesheet(&paths, TREATMENTS, AGES, Some("first"));
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    success(
        root,
        &corr_residualized("~ age + condition", "topvar:40", "edges:topk=5"),
    );
    support::native::configure_current_correlation(&paths, &db);
    let (_, manifest) = checked.manifest("all");
    assert_eq!(manifest["current_design_validation"]["de_checked"], true);
    assert_eq!(
        manifest["current_design_validation"]["correlation_checked"],
        true
    );
    assert_eq!(
        manifest["current_design_validation"]["full_freshness"],
        false
    );
    assert!(checked.survey_succeeds());
    let write_sheet = |groups, ages| {
        write_age_samplesheet(&paths, groups, ages, Some("unrelated change"));
    };
    write_sheet(TREATMENTS, AGES);
    assert!(checked.export("all").exists());
    write_sheet(TREATMENTS, CHANGED_AGES);
    assert!(checked.export("counts").exists());
    checked.reject("correlation");
    let mut switched = TREATMENTS;
    switched.swap(0, 4);
    write_sheet(switched, AGES);
    checked.reject("counts");
    write_sheet(TREATMENTS, AGES);
    let mut changed_config = ProjectConfig::load(&paths.config_path).unwrap();
    changed_config.corr.method = "kendall".parse().unwrap();
    save_config(&paths, &db, &changed_config);
    assert!(
        checked.export("all").exists(),
        "correlation method is outside the model-design check"
    );
    changed_config.deseq2.design = "~ 1".into();
    save_config(&paths, &db, &changed_config);
    checked.reject("counts");
}

#[test]
fn current_request_check_reconstructs_scientific_settings_and_selected_inputs() {
    let (temp, paths, db) = support::native::temporary_project();
    let root = temp.path();
    let checked = CheckedExport {
        root,
        flag: "--require-current",
    };
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let genes = root.join("selected-genes.txt");
    crate::support::native::write_gene_list(&genes, 0..60);
    let geneset = format!("genes:{}", genes.display());
    success(root, &corr_unadjusted(&geneset, "edges:topk=5"));
    support::native::configure_current_correlation(&paths, &db);
    let (_, manifest) = checked.manifest("all");
    assert_eq!(
        manifest["current_request_validation"]["requests"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(
        manifest["current_request_validation"]["external_files_locked"],
        false
    );
    assert!(checked.survey_succeeds());
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());

    let original_genes = fs::read(&genes).unwrap();
    fs::write(&genes, b"G0001\nG0002\n").unwrap();
    checked.reject("all");
    fs::write(&genes, original_genes).unwrap();

    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.corr.method = "kendall".parse().unwrap();
    save_config(&paths, &db, &config);
    checked.reject("all");
    config.corr.method = "pearson".parse().unwrap();
    save_config(&paths, &db, &config);

    let original_contrasts = db.list_contrasts().unwrap();
    let original_de = project_head(&db, OutputGroup::De);
    let original_corr = project_head(&db, OutputGroup::Corr);
    let original_settings = db.project().unwrap().config_json;
    fails_with_condition(
        root,
        &[
            "deseq2",
            "--design",
            "~ 0 + condition",
            "--contrast",
            "condition",
            "missing",
            "A",
        ],
        Condition::InvalidInput,
    );
    assert_eq!(db.list_contrasts().unwrap(), original_contrasts);
    assert_eq!(project_head(&db, OutputGroup::De), original_de);
    assert_eq!(db.project().unwrap().config_json, original_settings);
    fails_with_condition(
        root,
        &[
            "corr",
            "--adjust",
            "residualize",
            "--model",
            "~ missing_factor",
        ],
        Condition::InvalidInput,
    );
    assert_eq!(project_head(&db, OutputGroup::Corr), original_corr);
    assert_eq!(db.project().unwrap().config_json, original_settings);
    assert!(checked.export("all").exists());
    db.replace_contrasts(&[rnaa_storage::ContrastSpec::new(
        None,
        "condition".into(),
        "A".into(),
        "B".into(),
    )])
    .unwrap();
    checked.reject("de");
    assert!(
        exported(
            root,
            &["export", "--what", "de", "--require-current-design"]
        )
        .exists()
    );
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    assert_eq!(db.list_contrasts().unwrap(), original_contrasts);
    assert_eq!(project_head(&db, OutputGroup::De), original_de);
    let current_paths = published_paths(&paths, &db);
    let vst = current_paths.de_project_dir(db.project_id()).join("vst.h5");
    success(
        root,
        &corr_on_matrix(&vst, corr_unadjusted(&geneset, "edges:topk=5")),
    );
    assert!(
        ProjectConfig::load(&paths.config_path)
            .unwrap()
            .corr
            .matrix
            .is_none()
    );
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());
    let external = root.join("external-matrix.tsv");
    let mut matrix = support::tables::matrix(&vst).unwrap();
    matrix.values[0][0] += 1.0;
    rnaa_formats::matrix::fixture::write_matrix_tsv(&external, &matrix).unwrap();
    success(
        root,
        &corr_on_matrix(&external, corr_unadjusted(&geneset, "edges:topk=5")),
    );
    support::native::configure_current_correlation(&paths, &db);
    let custom_export = exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    assert!(custom_export.exists());
    let contents = fs::read(&external).unwrap();
    fs::write(&external, b"gene_id\tRUN1\nG0001\t1\n").unwrap();
    fails_with_condition(
        root,
        crate::support::commands::EXPORT_CURRENT_CORRELATION,
        Condition::InputChanged,
    );
    fs::write(&external, contents).unwrap();
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());
    let mut matrix_config = ProjectConfig::load(&paths.config_path).unwrap();
    let selection = matrix_config.corr.matrix.take();
    save_config(&paths, &db, &matrix_config);
    let switched = command(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    assert!(!switched.status.success());
    matrix_config.corr.matrix = selection;
    save_config(&paths, &db, &matrix_config);
    fs::remove_file(&external).unwrap();
    crate::support::commands::failure(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    assert!(custom_export.join("export-manifest.json").exists());
}
