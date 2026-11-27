use crate::support::catalog::assert_no_generation;
use crate::support::catalog::project_stage;
use crate::support::catalog::{generation_head, published_paths};
use crate::support::commands::{command, fails_with_condition, success};
use crate::support::project::{
    configure_project, edit_project_config, run_record, save_config, write_reference_sources,
};
use crate::support::quant::record_raw;
use crate::support::worker::CapturedWorker;
use rnaa_storage::{Database, ProjectConfig, ProjectPaths, generations::OutputGroup};
use std::{fs, path::Path};
fn setup() -> (tempfile::TempDir, Database, ProjectPaths) {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let crate::support::project::TestProject {
        paths,
        db,
        mut config,
    } = crate::support::project::TestProject::new(root);
    write_reference_sources(
        root,
        &mut config,
        ">tx1\nACGTTCGATCGGATCGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTGACTGATCGATCGTAGCTAGCTGATCGTAGCTAGCTAGCATCGA\n",
        "chr1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\"; gene_name \"Gene1\";\n",
    );
    config.resources.pool_root = root.join("resources").display().to_string();
    crate::support::project::save_config(&paths, &db, &config);
    (temp, db, paths)
}
#[test]
fn competing_reference_processes_publish_one_complete_bundle_and_reuse_it() {
    let (root, db, _paths) = setup();
    let children = [(); 2].map(|()| {
        CapturedWorker::start(
            crate::support::commands::root_command(root.path()).args(["refs", "prepare"]),
        )
    });
    let results = children.map(CapturedWorker::finish);
    for result in &results {
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let manifests = results
        .iter()
        .map(|result| {
            String::from_utf8_lossy(&result.stdout)
                .lines()
                .find_map(|line| line.strip_prefix("manifest\t").map(str::to_string))
                .unwrap()
        })
        .collect::<Vec<_>>();
    assert_eq!(manifests[0], manifests[1]);
    let heads = db.generation_heads().unwrap();
    assert_eq!(heads.len(), 1);
    assert_eq!(heads[0].output_group, OutputGroup::Refs);
    assert!(db.verify_generation_head(&heads[0]).unwrap());
    assert_eq!(db.list_artifacts().unwrap().len(), 6);
    assert_eq!(
        db.list_events(100)
            .unwrap()
            .iter()
            .filter(|event| event.message == "reference bundle prepared")
            .count(),
        1
    );
    let before = fs::read(&manifests[0]).unwrap();
    let jobs = db.list_job_attempts(100).unwrap().len();
    let cached = command(root.path(), &["refs", "prepare"]);
    assert!(cached.status.success());
    assert_eq!(fs::read(&manifests[0]).unwrap(), before);
    assert_eq!(db.list_job_attempts(100).unwrap().len(), jobs);
}
#[test]
fn reference_source_flags_apply_to_one_preparation() {
    let (root, db, paths) = setup();
    let base = ProjectConfig::load(&paths.config_path).unwrap();
    let before = fs::read(&paths.config_path).unwrap();
    let cdna = root.path().join("alternate.fa");
    let gtf = root.path().join("alternate.gtf");
    fs::copy(&base.refs.custom_cdna, &cdna).unwrap();
    fs::copy(&base.refs.custom_gtf, &gtf).unwrap();
    success(
        root.path(),
        &[
            "refs",
            "prepare",
            "--cdna",
            cdna.to_str().unwrap(),
            "--gtf",
            gtf.to_str().unwrap(),
        ],
    );
    let effective: ProjectConfig =
        serde_json::from_str(&db.project().unwrap().config_json).unwrap();
    assert_eq!(effective.refs.custom_cdna, cdna.to_str().unwrap());
    assert_eq!(effective.refs.custom_gtf, gtf.to_str().unwrap());
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
    success(root.path(), &["refs", "prepare"]);
    let effective: ProjectConfig =
        serde_json::from_str(&db.project().unwrap().config_json).unwrap();
    assert_eq!(effective.refs.custom_cdna, base.refs.custom_cdna);
    assert_eq!(effective.refs.custom_gtf, base.refs.custom_gtf);
    assert_eq!(fs::read(&paths.config_path).unwrap(), before);
}

#[test]
fn a_bad_reference_source_fails_without_replacing_registered_good_outputs() {
    let (root, db, paths) = setup();
    let valid = command(root.path(), &["refs", "prepare"]);
    assert!(valid.status.success());
    let previous = db.generation_heads().unwrap().remove(0);
    let index = previous
        .paths(&paths)
        .unwrap()
        .reference_dir(&previous.subject)
        .join("kallisto.index");
    let bytes = fs::read(&index).unwrap();
    fs::write(root.path().join("source.gtf"), "invalid annotation").unwrap();
    fails_with_condition(
        root.path(),
        &["refs", "prepare"],
        rnaa_storage::error::Condition::InvalidInput,
    );
    assert_eq!(db.generation_heads().unwrap(), vec![previous.clone()]);
    assert!(db.verify_generation_head(&previous).unwrap());
    assert_eq!(fs::read(index).unwrap(), bytes);
    assert_eq!(db.list_artifacts().unwrap().len(), 6);
    assert_eq!(db.list_job_attempts(1).unwrap()[0].state, "FAILED");
}

#[test]
fn annotation_changes_reuse_pruned_native_counts_but_index_changes_block_analysis() {
    use rnaa_storage::{RunRecord, RunState};
    use std::collections::BTreeMap;
    let (root, db, paths) = setup();
    db.upsert_run(&RunRecord {
        metadata: BTreeMap::from([("condition".into(), "A".into())]),
        ..run_record(db.project_id(), "synthetic", "RUN1", RunState::Verified)
    })
    .unwrap();
    let raw = paths.raw_run_dir("RUN1").join("run.fastq");
    fs::create_dir_all(raw.parent().unwrap()).unwrap();
    let sequence = fs::read_to_string(root.path().join("source.fa"))
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .to_string();
    fs::write(
        &raw,
        format!("@read\n{sequence}\n+\n{}\n", "I".repeat(sequence.len())).repeat(3),
    )
    .unwrap();
    record_raw(&db, "RUN1", &raw);
    fs::write(
        paths.samplesheet_path(),
        "run_accession\tcondition\nRUN1\tA\n",
    )
    .unwrap();
    success(
        root.path(),
        &["quant", "--worker-budget", "1", "--fastq-retention", "none"],
    );
    assert!(!raw.exists());
    let count_head = generation_head(&db, OutputGroup::Quant, "RUN1");
    let manifest = published_paths(&paths, &db)
        .quant_run_dir("RUN1")
        .join("rnaa_quant_manifest.json");
    let bytes = fs::read(&manifest).unwrap();
    let before = db.selected_reference().unwrap().unwrap();
    let quant_jobs = db
        .list_job_attempts(100)
        .unwrap()
        .iter()
        .filter(|job| job.stage.as_str() == "quant")
        .count();
    let gtf = root.path().join("source.gtf");
    let annotation = fs::read_to_string(&gtf).unwrap();
    fs::write(&gtf, annotation.replace("Gene1", "NewName")).unwrap();
    success(root.path(), &["refs", "prepare"]);
    let after = db.selected_reference().unwrap().unwrap();
    assert_eq!(before.index.checksum, after.index.checksum);
    assert_ne!(before.annotation.checksum, after.annotation.checksum);
    success(root.path(), &["quant"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), count_head);
    assert_eq!(fs::read(&manifest).unwrap(), bytes);
    assert_eq!(
        db.list_job_attempts(100)
            .unwrap()
            .iter()
            .filter(|job| job.stage.as_str() == "quant")
            .count(),
        quant_jobs
    );
    edit_project_config(&paths, |config| config.refs.index_k = 29);
    db.set_project_stage_state("normalize", rnaa_storage::ProjectStageState::Done, None)
        .unwrap();
    let status = command(root.path(), &["status"]);
    assert!(status.status.success());
    assert!(String::from_utf8_lossy(&status.stdout).contains("reference_ready\tno"));
    assert_eq!(
        project_stage(&db, "normalize").state,
        rnaa_storage::ProjectStageState::Pending
    );
    success(root.path(), &["refs", "prepare"]);
    assert_ne!(
        db.selected_reference().unwrap().unwrap().index.checksum,
        after.index.checksum
    );
    fails_with_condition(
        root.path(),
        &["normalize", "--design", "~ condition"],
        rnaa_storage::error::Condition::InvalidInput,
    );
    let run = db.get_run("RUN1").unwrap().unwrap();
    assert_eq!(run.state, RunState::QuantFailed);
    assert_no_generation(&db, OutputGroup::De, db.project_id());
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), count_head);
    assert_eq!(fs::read(manifest).unwrap(), bytes);
}

fn prepare_reference(root: &Path) {
    success(root, &["refs", "prepare"]);
}
fn selected(db: &Database) -> rnaa_storage::generations::GenerationHead {
    db.selected_reference().unwrap().unwrap().generation
}
fn index_k(paths: &ProjectPaths, db: &Database, k: usize) {
    configure_project(paths, db, |config| {
        config.refs.index_k = k;
        config.refs.index_threads = 1;
    });
}
#[test]
fn restored_index_options_select_original_reference_without_building_another_payload() {
    let (root, db, paths) = setup();
    index_k(&paths, &db, 31);
    prepare_reference(root.path());
    let first = selected(&db);
    let seal = first.payload_path.parent().unwrap().join("seal.json");
    let bytes = fs::read(&seal).unwrap();
    index_k(&paths, &db, 29);
    prepare_reference(root.path());
    let second = selected(&db);
    assert_ne!(first, second);
    index_k(&paths, &db, 31);
    prepare_reference(root.path());
    assert_eq!(selected(&db), first);
    assert_eq!(
        db.generation_head(OutputGroup::Refs, &first.subject)
            .unwrap()
            .unwrap(),
        first
    );
    assert_eq!(
        db.committed_generation_history(OutputGroup::Refs, &first.subject)
            .unwrap()
            .len(),
        2
    );
    assert_eq!(fs::read(seal).unwrap(), bytes);
    assert!(db.verify_generation_head(&second).unwrap());
    let attempts = db.list_job_attempts(100).unwrap();
    assert_eq!(
        attempts
            .iter()
            .filter(|attempt| attempt.stage.as_str() == "refs")
            .count(),
        3
    );
    assert!(attempts.iter().all(|attempt| attempt.state == "SUCCEEDED"));
    prepare_reference(root.path());
    assert_eq!(db.list_job_attempts(100).unwrap().len(), attempts.len());
}
#[test]
fn returning_to_another_retained_source_records_an_owned_reference_selection() {
    let (root, db, paths) = setup();
    prepare_reference(root.path());
    let first = selected(&db);
    let gtf = root.path().join("source.gtf");
    let original = fs::read_to_string(&gtf).unwrap();
    fs::write(&gtf, original.replace("Gene1", "GeneTwo")).unwrap();
    prepare_reference(root.path());
    let second = selected(&db);
    assert_ne!(first.subject, second.subject);
    fs::write(&gtf, &original).unwrap();
    prepare_reference(root.path());
    assert_eq!(selected(&db), first);
    let latest = db.list_job_attempts(1).unwrap().remove(0);
    assert_eq!(latest.stage.as_str(), "refs");
    assert_eq!(latest.state, "SUCCEEDED");
    assert_ne!(latest.attempt_id, first.attempt_id);
    assert_eq!(
        db.committed_generation_history(OutputGroup::Refs, &first.subject)
            .unwrap()
            .len(),
        1
    );
    assert_eq!(
        db.committed_generation_history(OutputGroup::Refs, &second.subject)
            .unwrap()
            .len(),
        1
    );
    assert!(db.verify_generation_head(&second).unwrap());
    assert!(
        db.selected_reference()
            .unwrap()
            .unwrap()
            .generation
            .payload_path
            .starts_with(fs::canonicalize(&paths.generations_dir).unwrap())
    );
}
#[test]
fn corrupt_historical_reference_is_preserved_and_rebuilt_in_a_fresh_generation() {
    let (root, db, paths) = setup();
    index_k(&paths, &db, 31);
    prepare_reference(root.path());
    let first = selected(&db);
    index_k(&paths, &db, 29);
    prepare_reference(root.path());
    let second = selected(&db);
    let corrupt = first
        .paths(&paths)
        .unwrap()
        .reference_dir(&first.subject)
        .join("kallisto.index");
    crate::support::shared_analysis::make_writable(&corrupt);
    fs::write(&corrupt, "corrupt historical index").unwrap();
    index_k(&paths, &db, 31);
    prepare_reference(root.path());
    let replacement = selected(&db);
    assert_ne!(replacement, first);
    assert_ne!(replacement, second);
    assert_eq!(replacement.request_sha256, first.request_sha256);
    assert_eq!(
        db.committed_generation_history(OutputGroup::Refs, &first.subject)
            .unwrap()
            .len(),
        3
    );
    assert!(db.verify_generation_head(&replacement).unwrap());
    assert!(db.verify_generation_head(&second).unwrap());
    assert_eq!(
        fs::read_to_string(corrupt).unwrap(),
        "corrupt historical index"
    );
}
#[test]
fn moved_identical_reference_sources_retain_the_payload_and_record_current_source_observations() {
    let (root, db, paths) = setup();
    prepare_reference(root.path());
    let first = selected(&db);
    let seal = first.payload_path.parent().unwrap().join("seal.json");
    let bytes = fs::read(&seal).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let cdna = root.path().join("renamed.fa");
    let gtf = root.path().join("renamed.gtf");
    fs::rename(&config.refs.custom_cdna, &cdna).unwrap();
    fs::rename(&config.refs.custom_gtf, &gtf).unwrap();
    config.refs.custom_cdna = cdna.display().to_string();
    config.refs.custom_gtf = gtf.display().to_string();
    save_config(&paths, &db, &config);
    prepare_reference(root.path());
    assert_eq!(selected(&db), first);
    assert_eq!(fs::read(seal).unwrap(), bytes);
    assert_eq!(
        db.committed_generation_history(OutputGroup::Refs, &first.subject)
            .unwrap()
            .len(),
        1
    );
    let event = db
        .list_events(100)
        .unwrap()
        .into_iter()
        .find(|event| event.message == "reference bundle selected from verified history")
        .unwrap();
    assert_eq!(
        event.context["source_observations"]["transcriptome"]["location"],
        config.refs.custom_cdna
    );
    db.selected_reference()
        .unwrap()
        .unwrap()
        .verify_current(
            &db,
            &config,
            rnaa_storage::references::ReferenceScope::Analysis,
            &rnaa_storage::Fence::never(),
        )
        .unwrap();
}
