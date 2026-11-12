//! Selection admission owns no CPU while waiting and preserves prior files.
use super::*;
use rnaa_core::{
    ProjectConfig,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ReservationOwner, ResourcePool},
};
use rnaa_stages::corr::preflight_gene_selection_checked;
use std::{
    fs, thread,
    time::{Duration, Instant},
};

#[test]
fn selection_waits_without_partial_claims_and_rejects_changed_frozen_sources() -> Result<()> {
    for mode in ["cancel", "matrix", "genes", "success"] {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        fs::create_dir_all(&paths.corr_dir)?;
        let mut config = ProjectConfig::default();
        config.resources.cpu_threads = 1;
        config.resources.memory_mb = 256;
        config.resources.disk_headroom_mb = 0;
        config.resources.wait_seconds = 15;
        config.resources.pool_root = root.path().join("pool").display().to_string();
        config.save(&paths.config_path)?;
        let db = Database::create(root.path(), &config)?;
        let matrix = root.path().join("matrix.tsv");
        let genes = root.path().join("genes.txt");
        let output = paths.corr_dir.join("selected_matrix.h5");
        let original = "gene_id\tA\tB\ng1\t0\t4\ng2\t-3\t3\ng3\t1\t1\n";
        fs::write(&matrix, original)?;
        fs::write(&genes, "g1\ng2\n")?;
        fs::write(&output, "previous")?;
        let spec = format!("genes:{}", genes.display());
        let inputs = vec![
            ManifestArtifact::snapshot("MATRIX", &matrix)?,
            ManifestArtifact::snapshot("GENE_SELECTION", &genes)?,
        ];
        let plan = preflight_gene_selection_checked(&matrix, &spec, &|| Ok(()))?.unwrap();
        let mut lease = JobLease::try_acquire(&db, "corr", None, &[])?.unwrap();
        let owned = lease.database();
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: lease.attempt_id().into(),
                stage: "corr".into(),
                run_accession: None,
            },
        )?;
        let pool = ResourcePool::open(Path::new(&config.resources.pool_root))?;
        let held_bytes = resources.limits().memory_bytes - plan.memory_bytes() + 1;
        let held = match pool.try_reserve(
            resources.limits(),
            ReservationOwner {
                project_root: root.path().into(),
                attempt_id: "test-blocker".into(),
                stage: "test.memory".into(),
                run_accession: None,
            },
            ResourceRequest {
                memory_bytes: held_bytes,
                ..Default::default()
            },
        )? {
            Admission::Granted(held) => held,
            Admission::Wait(reason) => bail!("unexpected blocker contention: {reason:?}"),
        };
        let worker_paths = paths.clone();
        let worker_matrix = matrix.clone();
        let worker = thread::spawn(move || {
            materialize_geneset_matrix(
                &worker_paths,
                &worker_matrix,
                &spec,
                &resources,
                &owned,
                &inputs,
            )
        });
        let start = Instant::now();
        loop {
            let planned = db
                .list_events(100)?
                .iter()
                .any(|event| event.message == "selection resources planned");
            if planned && pool.snapshot()?.reservations.len() == 1 {
                break;
            }
            assert!(
                !worker.is_finished(),
                "selection ended before its confirmed capacity wait"
            );
            assert!(start.elapsed() < Duration::from_secs(5));
            thread::sleep(Duration::from_millis(10));
        }
        assert!(!worker.is_finished());
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
        assert_eq!(pool.snapshot()?.memory_bytes, held_bytes);
        assert_eq!(fs::read(&output)?, b"previous");
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "matrix" => fs::write(&matrix, original.replace("-3", "-9"))?,
            "genes" => fs::write(&genes, "g1\ng3\n")?,
            _ => {}
        }
        drop(held);
        let start = Instant::now();
        while !worker.is_finished() {
            assert!(start.elapsed() < Duration::from_secs(10));
            thread::sleep(Duration::from_millis(10));
        }
        let result = worker.join().unwrap();
        if mode == "success" {
            assert_eq!(result?, output);
            assert_ne!(fs::read(&output)?, b"previous");
        } else {
            assert!(result.is_err());
            assert_eq!(fs::read(&output)?, b"previous");
        }
        assert!(pool.snapshot()?.reservations.is_empty());
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}
