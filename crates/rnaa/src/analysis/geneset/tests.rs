//! Selection admission owns no CPU while waiting and preserves prior files.
use super::*;
use crate::test_support::{AdmissionWorker, analysis_job, block_memory, project_fixture};
use rnaa_storage::{
    Fence,
    error::{Condition, condition},
    jobs::{JobOutcome, JobStage},
};
use std::fs;

#[test]
fn selection_waits_without_partial_claims_and_rejects_changed_frozen_sources() -> Result<()> {
    let modes = ["cancel", "matrix", "selector", "success"];
    for (biotype, mode) in [false, true]
        .into_iter()
        .flat_map(|biotype| modes.into_iter().map(move |mode| (biotype, mode)))
    {
        let (root, paths, db, config) = project_fixture(|_| {})?;
        let matrix = root.path().join("matrix.tsv");
        let genes = root.path().join("genes.txt");
        let output = paths.corr_dir.join("selected_matrix.h5");
        let original = "gene_id\tA\tB\ng1\t0\t4\ng2\t-3\t3\ng3\t1\t1\n";
        fs::write(&matrix, original)?;
        fs::write(&genes, "g1\ng2\n")?;
        fs::write(&output, "previous")?;
        let annotation = root.path().join("annotation.tsv");
        fs::write(
            &annotation,
            "gene_id\tgene_biotype\ng1\tcoding\ng2\tcoding\ng3\tother\n",
        )?;
        let spec = if biotype {
            "biotype:coding".parse()?
        } else {
            format!("genes:{}", genes.display()).parse()?
        };
        let mut inputs = vec![
            ManifestArtifact::snapshot("MATRIX", &matrix)?,
            ManifestArtifact::snapshot("GENE_SELECTION", &genes)?,
        ];
        let annotation_source = biotype
            .then(|| ManifestArtifact::snapshot("ANNOTATION", &annotation))
            .transpose()?;
        let plan = preflight_gene_selection(
            &inputs[0],
            annotation_source.as_ref(),
            &spec,
            &Fence::never(),
        )?
        .unwrap();
        inputs.extend(annotation_source);
        let (mut lease, resources) = analysis_job(&paths, &db, &config, JobStage::Corr)?;
        let owned = lease.database();
        let pool = resources.pool().clone();
        let held = block_memory(&resources, root.path(), plan.memory_bytes())?;
        let worker_paths = paths.clone();
        let worker_matrix = matrix.clone();
        let worker = AdmissionWorker::spawn(move || {
            materialize_geneset_matrix(
                ProjectCtx::new(&worker_paths, &owned, &config)
                    .with_execution(&resources, &Fence::from_env(&|| owned.check_job_now())),
                &worker_matrix,
                &spec,
                &inputs,
                None,
                0,
            )
            .map(|(path, _)| path)
        });
        worker.wait_blocked_by(&pool, &held)?;
        assert!(
            db.list_events(100)?
                .iter()
                .any(|event| event.message == "selection resources planned")
        );
        assert_eq!(fs::read(&output)?, b"previous");
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "matrix" => fs::write(&matrix, original.replace("-3", "-9"))?,
            "selector" if biotype => fs::write(
                &annotation,
                "gene_id\tgene_biotype\ng1\totherx\ng2\tcoding\ng3\tother\n",
            )?,
            "selector" => fs::write(&genes, "g1\ng3\n")?,
            _ => {}
        }
        drop(held);
        let result = worker.finish();
        if mode == "success" {
            assert_eq!(result?, output);
            assert_ne!(fs::read(&output)?, b"previous");
        } else {
            let error = result.unwrap_err();
            let expected = if mode == "cancel" {
                Condition::Cancelled
            } else {
                Condition::InputChanged
            };
            assert_eq!(condition(&error), Some(expected), "{mode}: {error:#}");
            assert_eq!(fs::read(&output)?, b"previous");
        }
        assert!(pool.snapshot()?.reservations.is_empty());
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}
