//! Metadata types, references and design admission through the native workflow.
use crate::support;
use crate::support::catalog::project_stage;
use crate::support::catalog::{project_head, published_paths};
use crate::support::commands::{
    assert_failure_condition, condition_contrast, fails_with_condition, measured_command,
};
use crate::support::project::edit_project_config;
use rnaa_storage::{
    ProjectStageState,
    error::Condition,
    generations::OutputGroup,
    metadata::{ColumnSpec, ColumnType},
};
use std::{fs, path::Path};
use support::native::{AGES, TREATMENTS, success, write_age_samplesheet};
use support::tables;

fn json(path: &Path) -> serde_json::Value {
    crate::support::tables::read_json(path)
}

#[test]
fn malformed_model_overrides_fail_before_creating_analysis_attempts() {
    let root = tempfile::tempdir().unwrap();
    let project = support::project::TestProject::new(root.path());
    let before = project.db.list_job_attempts(10).unwrap().len();
    for args in [
        ["deseq2", "--design", "~ condition +"],
        ["deseq2", "--reduced-design", "~ (batch"],
        ["normalize", "--design", "~"],
        ["corr", "--model", "~ offset(age) + condition"],
    ] {
        fails_with_condition(root.path(), &args, Condition::InvalidConfiguration);
    }
    for args in [
        vec!["deseq2", "--contrast", "condition", "A", "A"],
        vec![
            "deseq2",
            "--contrast",
            "condition",
            "B",
            "A",
            "--contrast",
            "condition",
            "B",
            "A",
        ],
    ] {
        fails_with_condition(root.path(), &args, Condition::InvalidInput);
    }
    assert_eq!(project.db.list_job_attempts(10).unwrap().len(), before);
}

#[test]
fn likelihood_ratio_design_is_validated_before_import() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    write_age_samplesheet(&paths, TREATMENTS, AGES, None);
    edit_project_config(&paths, |config| {
        config
            .metadata
            .columns
            .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    });
    let metrics = root.join("lrt-metrics.json");
    for (full, reduced) in [
        ("~ condition", "~ 0 + condition"),
        ("~ condition + log(age)", "~ age"),
        ("~ condition + age", "~ offset(age)"),
    ] {
        let output = measured_command(root, &metrics)
            .args(["deseq2", "--design", full, "--reduced-design", reduced])
            .output()
            .unwrap();
        assert_failure_condition(output.status, &metrics, Condition::InvalidInput);
        assert!(json(&metrics)["metrics"]["phases"]["de.import"].is_null());
    }
    success(
        root,
        &[
            "deseq2",
            "--design",
            "~ 0 + condition + age",
            "--reduced-design",
            "~ condition",
        ],
    );
    let head = project_head(&db, OutputGroup::De);
    let de = head.paths(&paths).unwrap().de_project_dir(db.project_id());
    assert_eq!(
        json(&de.join("deseq2_manifest.json"))["parameters"]["test"],
        "likelihood_ratio"
    );
}

#[test]
fn native_de_and_correlation_use_the_same_typed_model_and_declared_reference() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let numeric_labels = TREATMENTS.map(|level| if level == "A" { "1" } else { "2" });
    write_age_samplesheet(&paths, numeric_labels, AGES, None);
    let mut config = edit_project_config(&paths, |config| {
        config.metadata.columns.insert(
            "condition".into(),
            ColumnSpec {
                kind: ColumnType::Factor,
                levels: vec!["2".into(), "1".into()],
                reference: Some("2".into()),
            },
        );
        config
            .metadata
            .columns
            .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    });
    let before = fs::read(&paths.config_path).unwrap();
    success(
        root,
        &[
            "deseq2",
            "--design",
            "~ age + condition",
            "--contrast",
            "condition",
            "1",
            "2",
            "--contrast",
            "condition",
            "2",
            "1",
        ],
    );
    let de = project_head(&db, OutputGroup::De);
    let de_dir = de.paths(&paths).unwrap().de_project_dir(db.project_id());
    let contract = json(&de_dir.join("model_design.json"));
    assert_eq!(
        contract["metadata"]["columns"]["condition"]["type"],
        "factor"
    );
    assert_eq!(
        contract["metadata"]["columns"]["condition"]["levels"],
        serde_json::json!(["2", "1"])
    );
    assert_eq!(contract["metadata"]["columns"]["age"]["type"], "numeric");
    assert_eq!(contract["factor_references"]["condition"], "2");
    assert_eq!(contract["rank"], 3);
    assert_eq!(contract["residual_degrees_of_freedom"], 5);
    let mut forward = tables::de_table(&de_dir.join("de_condition_1_vs_2.h5"));
    let mut reverse = tables::de_table(&de_dir.join("de_condition_2_vs_1.h5"));
    let column = forward
        .headers()
        .unwrap()
        .iter()
        .position(|name| name == "log2FoldChange")
        .unwrap();
    let mut checked = 0;
    for (a, b) in forward.records().zip(reverse.records()) {
        let (a, b) = (a.unwrap(), b.unwrap());
        assert_eq!(&a[0], &b[0]);
        if let (Ok(a), Ok(b)) = (a[column].parse::<f64>(), b[column].parse::<f64>()) {
            assert!((a + b).abs() < 1e-10);
            checked += 1;
        }
    }
    assert!(
        checked > 400,
        "opposite resolved contrasts must yield opposite fitted effects"
    );
    let effective = db.catalog_config().unwrap();
    assert_eq!(effective.deseq2.design, "~ age + condition");
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    config.deseq2.design = effective.deseq2.design;
    config.save(&paths.config_path).unwrap();
    success(root, &["deseq2"]);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        de.generation_id
    );
    success(
        root,
        &crate::support::commands::corr_with_default_genes("~ age + condition", "edges:topk=5"),
    );
    let corr_contract = json(
        &published_paths(&paths, &db)
            .corr_dir
            .join("model_design.json"),
    );
    assert_eq!(contract["matrix"], corr_contract["matrix"]);
    assert_eq!(
        contract["coefficient_names"],
        corr_contract["coefficient_names"]
    );
    edit_project_config(&paths, |config| {
        config
            .metadata
            .columns
            .insert("condition".into(), ColumnSpec::new(ColumnType::Numeric));
    });
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    let states = db
        .list_runs()
        .unwrap()
        .into_iter()
        .map(|run| run.state)
        .collect::<Vec<_>>();
    crate::support::commands::failure(root, &["deseq2"]);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        de.generation_id
    );
    assert_eq!(
        states,
        db.list_runs()
            .unwrap()
            .into_iter()
            .map(|run| run.state)
            .collect::<Vec<_>>()
    );
    assert_eq!(
        project_stage(&db, "deseq2").state,
        ProjectStageState::Failed
    );
}

#[test]
fn preflight_rejects_confounding_missing_values_and_insufficient_biological_replication_without_a_generation()
 {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize"]);
    let head = project_head(&db, OutputGroup::De);
    let before = fs::read_dir(root.join(".rnaa_generations"))
        .unwrap()
        .count();
    let original = fs::read_to_string(paths.samplesheet_path()).unwrap();
    let mut confounded = "run_accession\tcondition\tbatch\n".to_string();
    for i in 1..=8 {
        let level = if i <= 4 { "A" } else { "B" };
        confounded.push_str(&format!("RUN{i}\t{level}\t{level}\n"));
    }
    fs::write(paths.samplesheet_path(), confounded).unwrap();
    fails_with_condition(
        root,
        &["normalize", "--design", "~ batch + condition"],
        Condition::InvalidInput,
    );
    fs::write(
        paths.samplesheet_path(),
        original.replace("RUN1\tA", "RUN1\tNA"),
    )
    .unwrap();
    edit_project_config(&paths, |config| {
        config.metadata.missing_values = vec!["NA".into()]
    });
    fails_with_condition(
        root,
        &["normalize", "--design", "~ condition"],
        Condition::InvalidInput,
    );
    fs::write(paths.samplesheet_path(), original).unwrap();
    edit_project_config(&paths, |config| config.metadata.minimum_replicates = 5);
    fails_with_condition(
        root,
        &crate::support::worker::DESEQ2_B_VS_A,
        Condition::InvalidInput,
    );
    assert_eq!(
        fs::read_dir(root.join(".rnaa_generations"))
            .unwrap()
            .count(),
        before,
        "preflight must fail before staging a replacement generation"
    );
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        head.generation_id
    );
    assert_eq!(
        project_stage(&db, "deseq2").state,
        ProjectStageState::Failed
    );
}

#[test]
fn reference_transforms_and_full_indicators_keep_the_same_fitted_group_effect() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let mut baseline: Option<Vec<Option<f64>>> = None;
    for formula in [
        "~ condition",
        "~ relevel(condition, ref='B')",
        "~ 0 + condition",
    ] {
        success(root, &condition_contrast(formula, "B", "A"));
        let current = published_paths(&paths, &db);
        let dir = current.de_project_dir(db.project_id());
        let contract = json(&dir.join("model_design.json"));
        if formula.contains("0 +") {
            assert!(contract["contrasts"][0]["reference"].is_null());
            assert_eq!(
                contract["contrasts"][0]["weights"],
                serde_json::json!([-1.0, 1.0])
            );
        }
        if formula.contains("relevel") {
            assert_eq!(contract["contrasts"][0]["reference"], "B");
            assert!(
                contract["contrasts"][0]["factor"]
                    .as_str()
                    .unwrap()
                    .contains("relevel")
            );
        }
        let mut reader = tables::de_table(&dir.join("de_condition_B_vs_A.h5"));
        let column = reader
            .headers()
            .unwrap()
            .iter()
            .position(|name| name == "log2FoldChange")
            .unwrap();
        let effects = reader
            .records()
            .map(|row| {
                row.unwrap()[column]
                    .parse::<f64>()
                    .ok()
                    .filter(|value| value.is_finite())
            })
            .collect::<Vec<_>>();
        if let Some(reference) = &baseline {
            let comparable = effects
                .iter()
                .zip(reference)
                .filter_map(|(a, b)| a.zip(*b))
                .collect::<Vec<(f64, f64)>>();
            assert!(comparable.len() > 400);
            let error = comparable
                .iter()
                .map(|(a, b)| (a - b).abs() / (1.0 + b.abs()))
                .fold(0.0_f64, f64::max);
            assert!(
                error < 1e-3,
                "equivalent coding changed the fitted contrast: {formula}, max relative error {error}"
            );
        } else {
            baseline = Some(effects);
        }
    }
}

#[test]
fn categorical_contrasts_preserve_the_two_group_zero_rule_with_a_third_expressed_group() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let reference = db.selected_reference().unwrap().unwrap();
    let mut sheet = "run_accession\tcondition\n".to_string();
    let mut runs = Vec::new();
    for i in 1..=8 {
        let run = format!("RUN{i}");
        let condition = if i <= 3 {
            "A"
        } else if i <= 6 {
            "B"
        } else {
            "C"
        };
        sheet.push_str(&format!("{run}\t{condition}\n"));
        let dir = paths.quant_run_dir(&run);
        let path = dir.join("abundance.tsv");
        let mut reader = crate::support::tables::tsv_reader()
            .from_path(&path)
            .unwrap();
        let header = reader.headers().unwrap().clone();
        let mut rows = reader
            .records()
            .map(|row| row.unwrap().iter().map(str::to_string).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        drop(reader);
        rows[0][3] = if condition == "C" { "1000" } else { "0" }.into();
        let mass = rows
            .iter()
            .map(|row| row[3].parse::<f64>().unwrap() / row[2].parse::<f64>().unwrap())
            .sum::<f64>();
        for row in &mut rows {
            row[4] = (1e6 * row[3].parse::<f64>().unwrap() / row[2].parse::<f64>().unwrap() / mass)
                .to_string();
        }
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(&path)
            .unwrap();
        writer.write_record(&header).unwrap();
        for row in rows {
            writer.write_record(row).unwrap();
        }
        writer.flush().unwrap();
        drop(writer);
        runs.push((run, dir));
    }
    rnaa_ingest::quant::declare_external_quant_batch(
        runs.iter().map(|(run, dir)| (run.as_str(), dir)),
        std::path::Path::new(&reference.index.path),
        "synthetic three-group character-contrast zero-rule fixture",
    )
    .unwrap();
    fs::write(paths.samplesheet_path(), sheet).unwrap();
    success(root, &condition_contrast("~ 0 + condition", "B", "A"));
    let dir = published_paths(&paths, &db).de_project_dir(db.project_id());
    let mut reader = tables::de_table(&dir.join("de_condition_B_vs_A.h5"));
    let headers = reader.headers().unwrap().clone();
    let effect = headers
        .iter()
        .position(|name| name == "log2FoldChange")
        .unwrap();
    let pvalue = headers.iter().position(|name| name == "pvalue").unwrap();
    let row = reader
        .records()
        .map(|row| row.unwrap())
        .find(|row| &row[0] == "G0000")
        .unwrap();
    assert_eq!(row[effect].parse::<f64>().unwrap(), 0.0);
    assert_eq!(row[pvalue].parse::<f64>().unwrap(), 1.0);
}

#[test]
fn warnings_about_covariate_units_are_printed_recorded_and_repeated_on_reuse() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    write_age_samplesheet(&paths, TREATMENTS, AGES.map(|age| 100 + age), None);
    edit_project_config(&paths, |config| {
        config
            .metadata
            .columns
            .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    });
    let warned = |design: &str| {
        let output = support::commands::command(
            root,
            &[
                "deseq2",
                "--design",
                design,
                "--contrast",
                "condition",
                "B",
                "A",
            ],
        );
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(output.status.success(), "{stderr}");
        stderr.contains("warning: the units of the numeric covariates")
            && stderr.contains("Centre and scale age")
    };
    assert!(warned("~ age + condition"));
    let head = project_head(&db, OutputGroup::De);
    let de = head.paths(&paths).unwrap().de_project_dir(db.project_id());
    assert_eq!(
        json(&de.join("deseq2_manifest.json"))["parameters"]["fit_warnings"][0]["kind"],
        "unscaled_covariates"
    );
    assert!(warned("~ age + condition"));
    assert_eq!(
        project_head(&db, OutputGroup::De),
        head,
        "the fit was not reused"
    );
    assert!(!warned("~ scale(age) + condition"));

    // Units far from zero, such as years, can stop the fit instead.
    write_age_samplesheet(&paths, TREATMENTS, AGES.map(|age| 1980 + age), None);
    let output = support::commands::command(root, &["deseq2", "--design", "~ age + condition"]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Centre and scale age"), "{stderr}");
}
