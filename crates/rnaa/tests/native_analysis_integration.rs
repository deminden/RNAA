//! Successful native analysis from deterministic synthetic abundance inputs.
use crate::support;
use crate::support::catalog::project_stage;
use crate::support::catalog::published_paths;
use crate::support::catalog::{eligibility, project_head, run_state};
use crate::support::commands::{
    corr_unadjusted, fails_with_condition, module_options, root_command,
};
use crate::support::project::{artifact_record, configure_project, save_config};
use rnaa_storage::{
    ArtifactKind, Database, Fence, ProjectConfig, RunState, error::Condition,
    generations::OutputGroup,
};
use std::{fs, io::Read, path::Path};
use support::native::{command, gzip, success};
use support::tables;

fn register_qc(db: &Database, run: &str, path: &Path, passed: u32) {
    let report = serde_json::json!({
        "mode": "single", "passed_reads": passed, "failed_reads": 100 - passed,
    });
    fs::write(path, report.to_string()).unwrap();
    db.record_artifact(&artifact_record(
        db.project_id(),
        Some(run),
        ArtifactKind::PreprocessReport,
        path,
    ))
    .unwrap();
}

#[test]
fn project_report_reads_sealed_native_results_without_an_export() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let pathways = root.join("pathways.gmt");
    fs::write(&pathways, support::native::synthetic_pathways(80)).unwrap();
    let mut args = corr_unadjusted("topvar:100", "edges:topk=5").to_vec();
    args.extend(module_options(&pathways));
    success(root, &args);
    let qc = paths.root.join("preprocess.json");
    register_qc(&db, "RUN1", &qc, 70);
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.quant.preprocess = true;
    config.quant.qc_gate.min_pass_rate = Some(0.8);
    let assessment =
        rnaa_storage::eligibility::assess(&db, &config, "RUN1", &Fence::never()).unwrap();
    assert_eq!(
        assessment.descriptor.state,
        rnaa_storage::eligibility::EligibilityState::Rejected
    );
    db.record_eligibility("RUN1", &assessment).unwrap();
    success(root, &["report", "--project", "--top", "2"]);
    let report = root.join("reports/project.md");
    let original = fs::read_to_string(&report).unwrap();
    configure_project(&paths, &db, |config| config.resources.memory_mb = 128);
    fs::rename(&paths.logs_dir, root.join("earlier-logs")).unwrap();
    let outside = tempfile::tempdir().unwrap();
    let log = outside.path().join("report.log");
    let logged = root_command(root)
        .env("RUST_LOG", "rnaa::calibration=trace")
        .arg("--log-file")
        .arg(&log)
        .args(["report", "--project", "--top", "2"])
        .output()
        .unwrap();
    assert!(logged.status.success(), "{:?}", logged.stderr);
    let trace = fs::read_to_string(log).unwrap();
    for phase in ["report.inspect", "report.render"] {
        assert!(trace.contains(&format!("reservation release RSS stage={phase}")));
    }
    assert!(!paths.logs_dir.exists());
    assert_eq!(fs::read_to_string(&report).unwrap(), original);
    let de = project_head(&db, OutputGroup::De);
    let corr = project_head(&db, OutputGroup::Corr);
    for required in [
        "Current runs, preprocessing QC and mapping",
        "Fail (pass_rate 0.7000 < 0.8000) | 70.0%",
        "RUN1",
        "Size factors: median",
        "Dispersion fit",
        "Reference `custom_",
        "Correlation reference `custom_",
        "Variance explained: PC1",
        "condition_B_vs_A",
        "## Modules",
        "Top over-represented pathways",
        "rsdeseq2",
        de.generation_id.as_str(),
        corr.generation_id.as_str(),
    ] {
        assert!(
            original.contains(required),
            "Missing {required:?} in\n{original}"
        );
    }
    assert!(
        !paths.exports_dir.exists() || fs::read_dir(&paths.exports_dir).unwrap().next().is_none()
    );
    let edges = corr
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id())
        .join("edges_topk.h5");
    support::shared_analysis::make_writable(&edges);
    fs::write(edges, "damage to sealed generation").unwrap();
    fails_with_condition(root, &["report", "--project"], Condition::InputChanged);
    assert_eq!(fs::read_to_string(report).unwrap(), original);
}

#[test]
fn native_de_and_correlation_reuse_and_invalidate_real_outputs() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let current_paths = || published_paths(&paths, &db);
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let de = current_paths().de_project_dir(db.project_id());
    let de_head = || project_head(&db, OutputGroup::De);
    let corr_head = || project_head(&db, OutputGroup::Corr);
    let first = de_head();
    let mut results = tables::de_table(&de.join("de_condition_B_vs_A.h5"));
    let rows = results
        .records()
        .map(|row| row.unwrap())
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 500);
    assert!(
        rows[..50]
            .iter()
            .filter(|row| row[2].parse::<f64>().unwrap_or_default() > 0.0)
            .count()
            >= 45
    );
    assert!(
        rows[50..100]
            .iter()
            .filter(|row| row[2].parse::<f64>().unwrap_or_default() < 0.0)
            .count()
            >= 45
    );
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    assert_eq!(de_head(), first);
    success(root, &corr_unadjusted("topvar:100", "edges:topk=5"));
    support::native::configure_current_correlation(&paths, &db);
    let first_corr = corr_head();
    let selected =
        self::support::tables::matrix(&current_paths().corr_dir.join("selected_matrix.h5"))
            .unwrap();
    let adjusted =
        self::support::tables::matrix(&current_paths().corr_dir.join("adjusted_matrix.h5"))
            .unwrap();
    assert_eq!(
        selected.values, adjusted.values,
        "none must preserve values"
    );
    success(root, &["corr"]);
    assert_eq!(
        corr_head(),
        first_corr,
        "identical request must reuse correlation"
    );
    success(root, &["corr", "--adjust", "residualize"]);
    support::native::configure_current_correlation(&paths, &db);
    assert_ne!(corr_head().request_sha256, first_corr.request_sha256);
    let abundance = paths.quant_run_dir("RUN1").join("abundance.tsv");
    let text = fs::read_to_string(&abundance).unwrap();
    fs::write(&abundance, text.replacen("\t100\t", "\t101\t", 1)).unwrap();
    crate::support::project::declare_run_abundance(
        &db,
        "RUN1",
        abundance.parent().unwrap(),
        "explicitly revised simulated abundance fixture",
    );
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    assert_ne!(
        de_head().request_sha256,
        first.request_sha256,
        "changed abundance content must recompute DE"
    );
    let edge_path = || {
        current_paths()
            .corr_project_dir(db.project_id())
            .join("edges_topk.h5")
    };
    crate::support::shared_analysis::make_writable(&edge_path());
    fs::write(edge_path(), b"corrupt output").unwrap();
    success(root, &["corr"]);
    let source = rnaa_storage::ManifestArtifact::snapshot("CORR_EDGES", &edge_path()).unwrap();
    let fence = rnaa_storage::Fence::never();
    let mut reader = rnaa_stages::analysis_tables::TextTableReader::open(&source, &fence).unwrap();
    let mut edges = String::new();
    reader.read_to_string(&mut edges).unwrap();
    reader.finish().unwrap();
    assert!(edges.starts_with("gene_a\tgene_b\tr"));
    let before_metadata = corr_head();
    let sheet = fs::read_to_string(paths.samplesheet_path()).unwrap();
    fs::write(
        paths.samplesheet_path(),
        sheet.replace("RUN1\tA", "RUN1\tC"),
    )
    .unwrap();
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    assert_eq!(corr_head(), before_metadata);
    success(root, &["deseq2"]);
    let updated: serde_json::Value = crate::support::tables::read_json(
        current_paths()
            .de_project_dir(db.project_id())
            .join("rnaa_deseq2_request.json"),
    );
    assert_eq!(
        updated["request"]["parameters"]["design_contract"]["columns"]["condition"]["values"][0],
        "C"
    );
    success(root, &["corr"]);
    assert_ne!(corr_head().request_sha256, before_metadata.request_sha256);
    fs::write(paths.samplesheet_path(), sheet).unwrap();
    success(root, &["deseq2"]);
    let genes = root.join("selection.txt");
    crate::support::native::write_gene_list(&genes, 0..100);
    let genes_spec = format!("genes:{}", genes.display());
    success(root, &["corr", "--geneset", &genes_spec]);
    support::native::configure_current_correlation(&paths, &db);
    let before_selection = corr_head().request_sha256;
    crate::support::native::write_gene_list(&genes, 10..110);
    success(root, &["corr"]);
    assert_ne!(corr_head().request_sha256, before_selection);
    let gmt = root.join("pathways.gmt");
    let pathways = crate::support::native::synthetic_pathways(50);
    fs::write(&gmt, &pathways).unwrap();
    let mut module_args = vec!["corr", "--module-top", "50"];
    module_args.extend(module_options(&gmt));
    success(root, &module_args);
    let module_generation = corr_head();
    assert!(
        fs::read_to_string(
            current_paths()
                .corr_project_dir(db.project_id())
                .join("module_fgsea.tsv")
        )
        .unwrap()
        .lines()
        .count()
            > 1
    );
    success(root, &module_args);
    assert_eq!(corr_head(), module_generation);
    fs::write(&gmt, pathways.replace("UP\t", "RENAMED\t")).unwrap();
    success(root, &module_args);
    assert_ne!(corr_head().request_sha256, module_generation.request_sha256);
    let jobs = db.list_job_attempts(100).unwrap();
    assert!(!jobs.is_empty());
    assert!(
        jobs.iter()
            .filter(|job| job.state == "SUCCEEDED")
            .all(|job| job.request_sha256.is_some()),
        "successful computations and reuses must both retain the scientific request identity: {jobs:?}"
    );
    let failures = jobs
        .iter()
        .filter(|job| job.state != "SUCCEEDED")
        .collect::<Vec<_>>();
    assert_eq!(
        failures.len(),
        1,
        "only the intentional stale-metadata rejection may fail"
    );
    assert_eq!(failures[0].stage, rnaa_storage::jobs::JobStage::Corr);
    assert_eq!(failures[0].state, "FAILED");
    assert!(failures[0].last_error.is_some());
}

#[test]
fn failed_replacements_keep_the_previous_native_analysis_generation() {
    use rnaa_storage::generations::OutputGroup;
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let de_args = [
        "deseq2",
        "--design",
        "~ condition",
        "--contrast",
        "condition",
        "B",
        "A",
    ];
    success(root, &de_args);
    let de = project_head(&db, OutputGroup::De);
    let failure = command(
        root,
        &["deseq2", "--contrast", "condition", "MISSING_LEVEL", "A"],
    );
    assert!(!failure.status.success());
    assert_eq!(project_head(&db, OutputGroup::De), de);
    assert!(db.verify_generation_head(&de).unwrap());
    assert!(
        db.list_artifacts()
            .unwrap()
            .iter()
            .filter(|a| a.run_accession.is_none() && a.path.contains("/payload/de/"))
            .all(|a| Path::new(&a.path).starts_with(&de.payload_path))
    );
    success(root, &de_args);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        de.generation_id,
        "retrying the original request reuses the prior successful generation"
    );

    success(root, &corr_unadjusted("topvar:100", "edges:topk=5"));
    let corr = project_head(&db, OutputGroup::Corr);
    for flags in [
        ["--adjust", "invalid"],
        ["--out", "edges:topk=0"],
        ["--module-neighbors", "40"],
    ] {
        let output = command(root, &["corr", flags[0], flags[1]]);
        assert_eq!(output.status.code(), Some(2), "{flags:?}");
    }
    assert_eq!(project_head(&db, OutputGroup::Corr), corr);
    assert!(db.verify_generation_head(&corr).unwrap());
    success(root, &corr_unadjusted("topvar:100", "edges:topk=5"));
    assert_eq!(
        project_head(&db, OutputGroup::Corr).generation_id,
        corr.generation_id
    );
    let vst = crate::support::catalog::published_vst(&paths, &db);
    let mut damaged = self::support::tables::matrix(&vst).unwrap();
    damaged.values[0][0] += 1.0;
    crate::support::shared_analysis::make_writable(&vst);
    rnaa_formats::matrix::fixture::write_expression_hdf5(&vst, &damaged, None).unwrap();
    assert!(
        !db.verify_generation(OutputGroup::De, db.project_id())
            .unwrap()
    );
    fails_with_condition(root, &["corr", "--adjust", "none"], Condition::InputChanged);
    assert_eq!(
        project_head(&db, OutputGroup::Corr).generation_id,
        corr.generation_id
    );
    success(root, &de_args);
    assert!(
        db.verify_generation(OutputGroup::De, db.project_id())
            .unwrap()
    );
    assert_ne!(
        project_head(&db, OutputGroup::De).generation_id,
        de.generation_id
    );
    success(root, &["corr", "--adjust", "none"]);
}

#[test]
fn native_normalization_publishes_and_reuses_its_own_complete_generation() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize", "--design", "~ condition"]);
    let head = project_head(&db, OutputGroup::De);
    assert_eq!(head.stage, "normalize");
    success(root, &["report", "--project"]);
    let report = fs::read_to_string(root.join("reports/project.md")).unwrap();
    assert!(report.contains("Variance explained: PC1"));
    assert!(
        db.verify_generation(OutputGroup::De, db.project_id())
            .unwrap()
    );
    let current = published_paths(&paths, &db);
    let transformed =
        self::support::tables::matrix(&current.de_project_dir(db.project_id()).join("vst.h5"))
            .unwrap();
    assert_eq!(
        (transformed.row_ids.len(), transformed.col_ids.len()),
        (500, 8)
    );
    assert!(
        db.list_artifacts()
            .unwrap()
            .iter()
            .any(|artifact| artifact.kind == rnaa_storage::ArtifactKind::SizeFactors)
    );
    success(root, &["normalize"]);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        head.generation_id
    );
    success(root, &corr_unadjusted("topvar:100", "edges:topk=5"));
    assert!(
        db.verify_generation(OutputGroup::Corr, db.project_id())
            .unwrap()
    );
}

#[test]
fn analysis_excludes_rejected_runs_and_refuses_a_matrix_from_an_old_qc_cohort() {
    use rnaa_storage::eligibility::EligibilityState;
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.quant.preprocess = true;
    save_config(&paths, &db, &config);
    for run in db.list_runs().unwrap() {
        let report = root.join(format!("{}_qc.json", run.run_accession));
        let passed = if run.run_accession == "RUN1" { 80 } else { 100 };
        register_qc(&db, &run.run_accession, &report, passed);
    }
    support::native::normalize_and_correlate(root);
    let de = project_head(&db, OutputGroup::De);
    let corr = project_head(&db, OutputGroup::Corr);
    let old_matrix = crate::support::catalog::published_vst(&paths, &db);
    let abundance = paths.quant_run_dir("RUN1").join("abundance.tsv");
    let counts = fs::read(&abundance).unwrap();
    config.quant.qc_gate.min_pass_rate = Some(0.95);
    config.save(&paths.config_path).unwrap();
    success(root, &["qc", "reevaluate"]);
    assert_eq!(
        eligibility(&db, "RUN1").descriptor.state,
        EligibilityState::Rejected
    );
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    let external_matrix = root.join("externally_supplied_old_matrix.tsv");
    self::support::tables::export_matrix(&old_matrix, &external_matrix).unwrap();
    fails_with_condition(
        root,
        &["corr", "--matrix", external_matrix.to_str().unwrap()],
        Condition::InvalidInput,
    );
    assert_eq!(project_head(&db, OutputGroup::De), de);
    assert_eq!(project_head(&db, OutputGroup::Corr), corr);
    success(root, &["normalize"]);
    let matrix =
        self::support::tables::matrix(&crate::support::catalog::published_vst(&paths, &db))
            .unwrap();
    assert_eq!(matrix.col_ids.len(), 7);
    assert!(!matrix.col_ids.contains(&"BIO0".to_string()));
    // --matrix was persisted by neither failed invocation; the default is current DE.
    success(root, &["corr"]);
    assert_eq!(fs::read(&abundance).unwrap(), counts);
    config.quant.qc_gate.min_pass_rate = Some(0.6);
    config.save(&paths.config_path).unwrap();
    let stale = command(root, &["corr"]);
    assert!(!stale.status.success());
    success(root, &["normalize"]);
    let matrix =
        self::support::tables::matrix(&crate::support::catalog::published_vst(&paths, &db))
            .unwrap();
    assert_eq!(matrix.col_ids.len(), 8);
    assert_eq!(fs::read(&abundance).unwrap(), counts);
    let before = run_state(&db, "RUN1");
    fs::write(root.join("RUN1_qc.json"), "corrupt report").unwrap();
    success(root, &["normalize"]);
    assert_eq!(
        run_state(&db, "RUN1"),
        before,
        "invalid QC evidence must not demote completed counts during analysis validation"
    );
    assert_eq!(
        eligibility(&db, "RUN1").descriptor.state,
        EligibilityState::InvalidEvidence
    );
    assert_eq!(fs::read(&abundance).unwrap(), counts);
}

#[test]
fn changed_annotations_refresh_analysis_and_changed_reference_rejects_supplied_counts() {
    use rnaa_storage::{ProjectStageState, generations::OutputGroup};
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    let first_de = project_head(&db, OutputGroup::De);
    let first_corr = project_head(&db, OutputGroup::Corr);
    let first_ref = db.selected_reference().unwrap().unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let old_gtf = fs::File::open(&config.refs.custom_gtf).unwrap();
    let mut decoded = String::new();
    std::io::Read::read_to_string(
        &mut flate2::read::MultiGzDecoder::new(old_gtf),
        &mut decoded,
    )
    .unwrap();
    gzip(
        Path::new(&config.refs.custom_gtf),
        decoded.replace("SymbolG", "RenamedG"),
    );
    success(root, &["refs", "prepare"]);
    let second_ref = db.selected_reference().unwrap().unwrap();
    assert_eq!(first_ref.index.checksum, second_ref.index.checksum);
    assert_ne!(
        first_ref.annotation.checksum,
        second_ref.annotation.checksum
    );
    assert_eq!(project_stage(&db, "corr").state, ProjectStageState::Pending);
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    assert_eq!(project_head(&db, OutputGroup::Corr), first_corr);
    success(root, &["normalize"]);
    assert_ne!(project_head(&db, OutputGroup::De), first_de);
    assert!(
        db.list_runs()
            .unwrap()
            .iter()
            .all(|run| run.state == RunState::QuantDone)
    );
    success(root, &["corr"]);
    let current_de = project_head(&db, OutputGroup::De);
    let count_path = paths.quant_run_dir("RUN1").join("abundance.tsv");
    let data = fs::read(&count_path).unwrap();
    config.refs.index_k = 29;
    config.save(&paths.config_path).unwrap();
    success(root, &["refs", "prepare"]);
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    let incompatible = command(root, &["normalize"]);
    assert!(!incompatible.status.success());
    assert!(
        db.list_runs()
            .unwrap()
            .iter()
            .all(|run| run.state == RunState::QuantFailed)
    );
    assert_eq!(project_head(&db, OutputGroup::De), current_de);
    assert_eq!(fs::read(count_path).unwrap(), data);
}
