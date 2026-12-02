//! Annotation contention must not pin CPU or replace the published generation.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::{corr_on_matrix, corr_unadjusted, fails_with_condition};
use crate::support::project::edit_project_config;
use crate::support::worker::{assert_no_reservations, fail_command_at_capacity_wait};
use flate2::read::GzDecoder;
use rnaa_stages::corr::preflight_correlation_annotations;
use rnaa_storage::{
    ArtifactKind, Fence,
    error::Condition,
    generations::OutputGroup,
    resources::ResourcePool,
    util::{Sha256, file_checksum},
};
use std::{fs, io::Read};
use support::native::{copy_workflow_matrix, gzip, success};

#[test]
fn annotation_waits_without_cpu_and_cancel_changed_sources_or_capacity_refusal_preserve_results() {
    let (root, paths, db) = crate::support::native::temporary_project();
    let matrix = copy_workflow_matrix(root.path());
    let arguments =
        |output: &'static str| corr_on_matrix(&matrix, corr_unadjusted("topvar:100", output));
    let pool_root = root.path().join("annotation-pool");
    let config = edit_project_config(&paths, |config| {
        config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 30);
        config.corr.threads = 1;
    });
    // Keep long labels out of the input matrix so the competing claim blocks
    // annotation without holding up metadata or adjustment first.
    let gtf = std::path::Path::new(&config.refs.custom_gtf);
    let mut text = String::new();
    GzDecoder::new(fs::File::open(gtf).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let text = text.replace(
        "gene_name \"Symbol",
        &format!("gene_name \"{}Symbol", "N".repeat(80 * 1024)),
    );
    gzip(gtf, &text);
    success(root.path(), &arguments("edges:topk=5"));
    let previous = project_head(&db, OutputGroup::Corr);
    let previous_paths = previous.paths(&paths).unwrap();
    let directory = previous_paths.corr_project_dir(db.project_id());
    let sidecar = directory.join("edges_topk_annotated.h5");
    let hash = file_checksum::<Sha256>(&sidecar).unwrap();
    let annotation =
        std::path::PathBuf::from(db.selected_reference().unwrap().unwrap().annotation.path);
    let original = fs::read(&annotation).unwrap();
    let sealed_permissions = fs::metadata(&annotation).unwrap().permissions();
    let plan = preflight_correlation_annotations(
        &[(ArtifactKind::CorrEdges, directory.join("edges_topk.h5"))],
        &annotation,
        &Fence::never(),
    )
    .unwrap()
    .unwrap();
    assert!(plan.memory_bytes() > 160 * 1024 * 1024);
    let config = edit_project_config(&paths, |config| config.resources.memory_mb = 512);
    let held_bytes =
        config.resources.limits().unwrap().memory_bytes - plan.memory_bytes() + 1024 * 1024;
    let pool = ResourcePool::open(&pool_root).unwrap();
    let metrics = root.path().join("worker.metrics.json");
    for cancel in [true, false] {
        let held = crate::support::worker::block_memory(&pool, &config, root.path(), held_bytes);
        fail_command_at_capacity_wait(
            (&db, &pool),
            (root.path(), &metrics),
            "corr.annotate",
            &arguments("edges:topk=6"),
            held,
            (!cancel).then_some(|| {
                let mut changed = original.clone();
                let index = changed.iter().position(|byte| *byte == b'N').unwrap();
                changed[index] = b'M';
                crate::support::shared_analysis::overwrite(&annotation, changed);
            }),
        );
        if !cancel {
            fs::write(&annotation, &original).unwrap();
            fs::set_permissions(&annotation, sealed_permissions.clone()).unwrap();
        }
        assert_eq!(project_head(&db, OutputGroup::Corr), previous);
        assert_eq!(file_checksum::<Sha256>(&sidecar).unwrap(), hash);
        assert!(db.verify_generation_head(&previous).unwrap());
    }
    let mut config = edit_project_config(&paths, |config| {
        config.resources.memory_mb = (plan.memory_bytes() - 1) / (1024 * 1024);
    });
    fails_with_condition(
        root.path(),
        &arguments("edges:topk=6"),
        Condition::ResourceRefused,
    );
    assert_eq!(project_head(&db, OutputGroup::Corr), previous);
    assert_eq!(file_checksum::<Sha256>(&sidecar).unwrap(), hash);
    assert_no_reservations(&pool);
    // Final publication contention and refusal have phase-specific fixtures.
    // Here dense must publish without creating the top-k annotation sidecar.
    config.resources.memory_mb = 512;
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments("dense"));
    let dense = project_head(&db, OutputGroup::Corr);
    assert_ne!(dense, previous);
    assert_eq!(file_checksum::<Sha256>(&sidecar).unwrap(), hash);
    assert!(
        !dense
            .paths(&paths)
            .unwrap()
            .corr_project_dir(db.project_id())
            .join("edges_topk_annotated.h5")
            .exists()
    );
    assert_no_reservations(&pool);
    let unavailable = root.path().join("unavailable-pool");
    fs::write(&unavailable, "not a directory").unwrap();
    config.resources.pool_root = unavailable.display().to_string();
    config.save(&paths.config_path).unwrap();
    success(root.path(), &arguments("edges:topk=5"));
    assert_eq!(project_head(&db, OutputGroup::Corr), previous);
}
