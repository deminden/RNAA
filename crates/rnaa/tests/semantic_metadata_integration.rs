//! Scientific reuse ignores unrelated metadata and consumes current used values.
use self::support::tables::matrix as read_matrix_tsv;
use crate::support;
use crate::support::catalog::annotated_run;
use crate::support::catalog::project_head as head;
use crate::support::commands::fails_with_condition;
use rnaa_storage::{
    ManifestArtifact, ProjectPaths,
    error::Condition,
    generations::OutputGroup,
    metadata::{ColumnSpec, ColumnType},
};
use std::fs;
use support::native::{AGES, CHANGED_AGES, TREATMENTS, success};

fn sheet(paths: &ProjectPaths, ages: [impl std::fmt::Display; 8], reverse: bool) {
    use std::fmt::Write as _;
    let mut text = "notes\tage\trun_accession\tcondition\tread1_path\tunused_score\n".to_string();
    for index in 0..8 {
        let i = if reverse { 7 - index } else { index };
        writeln!(
            text,
            "annotation {i}\t{}\tRUN{}\t{}\t/new/location/{i}.fastq\tunavailable",
            ages[i],
            i + 1,
            TREATMENTS[i]
        )
        .unwrap();
    }
    fs::write(paths.samplesheet_path(), text).unwrap();
}

#[test]
fn operational_and_unused_metadata_reuse_results_and_retain_each_attempts_source_witness() {
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    support::native::configure_current_correlation(&paths, &db);
    let de = head(&db, OutputGroup::De);
    let corr = head(&db, OutputGroup::Corr);
    let mut run = annotated_run(&db, "RUN1");
    run.metadata
        .insert("operational_note".into(), "new catalog annotation".into());
    db.upsert_run(&run).unwrap();
    sheet(&paths, [21, 22, 20, 23, 21, 23, 20, 22], true);
    crate::support::project::edit_project_config(&paths, |config| {
        config
            .metadata
            .columns
            .insert("unused_score".into(), ColumnSpec::new(ColumnType::Numeric));
        config
            .metadata
            .columns
            .insert("notes".into(), ColumnSpec::new(ColumnType::Ignore));
        config.metadata.missing_values = vec!["not collected".into()];
        config.metadata.minimum_replicates = 3;
        config.corr.model = "unused when adjustment is none".into();
    });
    success(root, &["corr"]);
    success(root, &["normalize"]);
    assert_eq!(head(&db, OutputGroup::De), de);
    assert_eq!(head(&db, OutputGroup::Corr), corr);
    assert!(db.verify_generation_head(&de).unwrap());
    assert!(db.verify_generation_head(&corr).unwrap());
    let source =
        ManifestArtifact::snapshot("SAMPLESHEET_SOURCE", &paths.samplesheet_path()).unwrap();
    let events = db.list_events(1000).unwrap();
    let reused = events
        .iter()
        .filter(|event| {
            event.context["metadata_witnesses"].is_array()
                && event.context["generation_id"]
                    .as_str()
                    .is_some_and(|id| id == de.generation_id || id == corr.generation_id)
        })
        .collect::<Vec<_>>();
    assert_eq!(reused.len(), 2);
    for event in reused {
        let witnesses: Vec<ManifestArtifact> =
            serde_json::from_value(event.context["metadata_witnesses"].clone()).unwrap();
        let witness = witnesses
            .iter()
            .find(|w| w.kind == "SAMPLESHEET_SOURCE")
            .unwrap();
        assert_eq!(witness.checksum, source.checksum);
        assert_ne!(witness.path, source.path);
        assert!(witness.matches_file().unwrap());
        assert_eq!(
            event.context["configuration_observation"]["schema"]["columns"]["unused_score"]["type"],
            "numeric"
        );
    }
    let descriptor: serde_json::Value = crate::support::tables::read_json(
        de.paths(&paths)
            .unwrap()
            .de_project_dir(db.project_id())
            .join("rnaa_deseq2_request.json"),
    );
    assert!(
        descriptor["request"]["inputs"]
            .as_array()
            .unwrap()
            .iter()
            .all(|input| !["SAMPLESHEET", "SAMPLESHEET_SOURCE", "METADATA"]
                .contains(&input["role"].as_str().unwrap()))
    );
    assert!(
        descriptor["request"]["parameters"]["design_contract"]["columns"]
            .get("notes")
            .is_none()
    );
    assert!(
        descriptor["input_witnesses"]
            .as_array()
            .unwrap()
            .iter()
            .any(|w| w["kind"] == "SAMPLESHEET_SOURCE")
    );
}

#[test]
fn correlation_only_covariate_changes_reuse_de_and_fit_current_values() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    support::project::declare_metadata_column(&paths, "age", ColumnType::Numeric);
    sheet(&paths, AGES, false);
    success(root, &["normalize"]);
    success(
        root,
        &crate::support::commands::corr_with_default_genes("~ age + condition", "edges:topk=5"),
    );
    support::native::configure_current_correlation(&paths, &db);
    let de = head(&db, OutputGroup::De);
    let previous = head(&db, OutputGroup::Corr);
    let old_matrix = read_matrix_tsv(
        &previous
            .paths(&paths)
            .unwrap()
            .corr_dir
            .join("adjusted_matrix.h5"),
    )
    .unwrap();
    sheet(&paths, CHANGED_AGES, true);
    // No DE rerun: its model never used age, but the consumer does.
    success(root, &["corr"]);
    let current = head(&db, OutputGroup::Corr);
    assert_ne!(current.generation_id, previous.generation_id);
    assert_eq!(head(&db, OutputGroup::De), de);
    let model: serde_json::Value = crate::support::tables::read_json(
        current
            .paths(&paths)
            .unwrap()
            .corr_dir
            .join("model_design.json"),
    );
    let ages = CHANGED_AGES.map(f64::from);
    assert_eq!(
        model["metadata"]["columns"]["age"]["values"],
        serde_json::json!(ages)
    );
    let adjusted = read_matrix_tsv(
        &current
            .paths(&paths)
            .unwrap()
            .corr_dir
            .join("adjusted_matrix.h5"),
    )
    .unwrap();
    let difference = old_matrix
        .values
        .iter()
        .flatten()
        .zip(adjusted.values.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    assert!(difference > 1e-4);
    for row in adjusted.values.iter().take(20) {
        let dot = row.iter().zip(ages).map(|(x, age)| x * age).sum::<f64>();
        let scale = 1.0
            + row
                .iter()
                .zip(ages)
                .map(|(x, age)| (x * age).abs())
                .sum::<f64>();
        assert!(
            dot.abs() < scale * 1e-8,
            "residuals must remove the current covariate"
        );
    }
    sheet(&paths, CHANGED_AGES.map(|age| format!("{age}.0")), false);
    success(root, &["corr"]);
    success(root, &["normalize"]);
    assert_eq!(head(&db, OutputGroup::Corr), current);
    assert_eq!(head(&db, OutputGroup::De), de);
    // Restoring the original covariate values selects its exact historical fit.
    sheet(&paths, AGES, true);
    success(root, &["corr"]);
    assert_eq!(head(&db, OutputGroup::Corr), previous);
    assert_eq!(head(&db, OutputGroup::De), de);
    assert!(db.verify_generation_head(&current).unwrap());
}

#[test]
fn changes_to_producer_model_values_reject_stale_matrices_then_recompute() {
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    support::native::configure_current_correlation(&paths, &db);
    let de = head(&db, OutputGroup::De);
    let corr = head(&db, OutputGroup::Corr);
    let text = fs::read_to_string(paths.samplesheet_path()).unwrap();
    fs::write(
        paths.samplesheet_path(),
        text.replace("\tA\n", "\tcontrol\n")
            .replace("\tB\n", "\ttreated\n"),
    )
    .unwrap();
    fails_with_condition(root, &["corr"], Condition::InputChanged);
    assert_eq!(head(&db, OutputGroup::De), de);
    assert_eq!(head(&db, OutputGroup::Corr), corr);
    success(root, &["normalize"]);
    success(root, &["corr"]);
    assert_ne!(head(&db, OutputGroup::De).generation_id, de.generation_id);
    let matrix_digest = |generation: &rnaa_storage::generations::GenerationHead| {
        let path = generation.paths(&paths).unwrap();
        rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(
            &path.de_project_dir(db.project_id()).join("vst.h5"),
        )
        .unwrap()
    };
    if matrix_digest(&de) == matrix_digest(&head(&db, OutputGroup::De)) {
        assert_eq!(head(&db, OutputGroup::Corr), corr);
    } else {
        assert_ne!(
            head(&db, OutputGroup::Corr).generation_id,
            corr.generation_id
        );
    }
    assert!(db.verify_generation_head(&de).unwrap());
    assert!(db.verify_generation_head(&corr).unwrap());
}
