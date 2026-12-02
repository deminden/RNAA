//! Resource admission fixtures for in-process tests.
#[path = "../tests/support/qc.rs"]
pub(super) mod qc;

use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, bail};
use rnaa_stages::analysis_request::{
    AnalysisRequest, CorrOptions, CorrelationRequestInputs, ModelPreparation,
};
use rnaa_storage::resources::{
    Admission, ExecutionResources, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
    ResourceReservation,
};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, ReferenceBundle, StageManifest,
    error::{Condition, condition},
    jobs::{JobLease, JobStage},
    model::StageOutput,
};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    sync::mpsc,
    thread,
    time::Duration,
};

pub(super) fn analysis_witnesses(
    outputs: &[StageOutput],
    fence: &Fence<'_>,
) -> Result<BTreeMap<PathBuf, ManifestArtifact>> {
    outputs
        .iter()
        .map(|(kind, path)| {
            Ok((
                path.clone(),
                ManifestArtifact::snapshot_checked(kind.as_str(), path, fence)?,
            ))
        })
        .collect()
}

#[derive(Debug)]
pub(super) struct InjectedRollback;

impl std::fmt::Display for InjectedRollback {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("injected publication rollback")
    }
}
impl std::error::Error for InjectedRollback {}

pub(super) fn project_fixture(
    configure: impl FnOnce(&mut ProjectConfig),
) -> Result<(tempfile::TempDir, ProjectPaths, Database, ProjectConfig)> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let mut config = ProjectConfig {
        resources: ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 256,
            disk_headroom_mb: 0,
            wait_seconds: 15,
        },
        ..Default::default()
    };
    configure(&mut config);
    config.save(&paths.config_path)?;
    let db = Database::create(root.path(), &config)?;
    Ok((root, paths, db, config))
}

pub(super) fn analysis_job(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    stage: JobStage,
) -> Result<(JobLease, ExecutionResources)> {
    let lease = JobLease::try_acquire(db, stage, None, &[])?.context("fixture lease")?;
    let resources = ProjectCtx::new(paths, &lease.database(), config).open_resources(
        stage.as_str(),
        lease.attempt_id(),
        None,
    )?;
    Ok((lease, resources))
}

pub(super) fn correlation_request(
    matrix: &Path,
    sheet: &Path,
    config: &ProjectConfig,
) -> Result<AnalysisRequest<CorrOptions>> {
    let fence = &rnaa_storage::Fence::never();
    CorrelationRequestInputs::capture_checked(matrix, sheet, None, config, None, fence)?
        .prepare_checked(config, None, ModelPreparation::Configured, fence)
}

pub(super) fn de_inputs(
    paths: &ProjectPaths,
    runs: usize,
    mapping_name: &str,
) -> Result<ReferenceBundle> {
    for i in 0..runs {
        let dir = paths.quant_run_dir(&format!("R{i}"));
        fs::create_dir_all(&dir)?;
        fs::write(
            dir.join("abundance.tsv"),
            "target_id\tlength\teff_length\test_counts\ttpm\nt1\t10\t5\t1\t1\n",
        )?;
        fs::write(dir.join("rnaa_quant_import.json"), "{}")?;
    }
    let mapping = paths.root.join(mapping_name);
    fs::write(&mapping, "target_id\tgene_id\nt1\tg1\n")?;
    Ok(ReferenceBundle {
        id: "test".into(),
        organism: "test".into(),
        ensembl_release: "test".into(),
        cdna_path: mapping.clone(),
        gtf_path: mapping.clone(),
        kallisto_index_path: mapping.clone(),
        tx2gene_path: mapping.clone(),
        gene_annotation_path: None,
        manifest_path: mapping,
    })
}

pub(super) fn write_fixture_manifest(path: &Path, stage: &str, id: &str) -> Result<()> {
    rnaa_storage::util::write_json_pretty(
        path,
        &StageManifest {
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            ..StageManifest::completed(stage, id, String::new())
        },
    )
}

pub(super) fn change_first_byte(path: &Path) -> Result<Vec<u8>> {
    let mut bytes = fs::read(path)?;
    bytes[0] ^= 1;
    fs::write(path, &bytes)?;
    Ok(bytes)
}

pub(super) fn change_catalog_missing_values(db: &Database, config_path: &Path) -> Result<()> {
    let mut config = ProjectConfig::load(config_path)?;
    config
        .metadata
        .missing_values
        .push("fixture missing token".into());
    db.set_project_config(&config)
}

#[track_caller]
pub(super) fn assert_admission_failure<T>(result: Result<T>, expected: Condition) {
    let error = result.err().expect("admission should fail");
    assert_eq!(condition(&error), Some(expected), "{error:#}");
}

pub(super) fn block_memory(
    resources: &ExecutionResources,
    root: &Path,
    required: u64,
) -> Result<ResourceReservation> {
    let limits = resources.limits();
    let memory_bytes = limits
        .memory_bytes
        .checked_sub(required)
        .and_then(|bytes| bytes.checked_add(1))
        .context("fixture memory must fit the pool before contention")?;
    hold_memory(resources, root, memory_bytes)
}

pub(super) fn hold_memory(
    resources: &ExecutionResources,
    root: &Path,
    memory_bytes: u64,
) -> Result<ResourceReservation> {
    match resources.pool().try_reserve(
        resources.limits(),
        ReservationOwner::new(fs::canonicalize(root)?, "test.memory", "test-blocker", None),
        ResourceRequest::compute(0, memory_bytes),
    )? {
        Admission::Granted(held) => Ok(held),
        Admission::Wait(reason) => bail!("fixture blocker could not claim memory: {reason:?}"),
    }
}

enum WorkerEvent<T> {
    Waiting,
    Finished(Result<T>),
}

pub(super) struct AdmissionWorker<T> {
    events: mpsc::Receiver<WorkerEvent<T>>,
    thread: thread::JoinHandle<()>,
}

impl<T: Send + 'static> AdmissionWorker<T> {
    pub(super) fn blocked_correlation(
        project: ProjectCtx<'_>,
        memory: u64,
        work: impl FnOnce(StageCtx<'_>) -> Result<T> + Send + 'static,
    ) -> Result<(Self, JobLease, ResourceReservation, ResourcePool)> {
        let ProjectCtx { paths, db, config } = project;
        let (lease, resources) = analysis_job(paths, db, config, JobStage::Corr)?;
        let held = block_memory(&resources, &paths.root, memory)?;
        let pool = resources.pool().clone();
        let owned = lease.database();
        let paths = paths.clone();
        let config = config.clone();
        let worker = Self::spawn(move || {
            let fence = owned.job_fence();
            work(ProjectCtx::new(&paths, &owned, &config).with_execution(&resources, &fence))
        });
        Ok((worker, lease, held, pool))
    }

    pub(super) fn spawn(work: impl FnOnce() -> Result<T> + Send + 'static) -> Self {
        let (send, events) = mpsc::channel();
        let thread = thread::spawn(move || {
            let waiting = send.clone();
            rnaa_runtime::test_wait::observe_while("resource capacity wait", move || {
                waiting.send(WorkerEvent::Waiting).is_ok()
            });
            let _ = send.send(WorkerEvent::Finished(work()));
        });
        Self { events, thread }
    }

    #[track_caller]
    pub(super) fn wait_blocked_by(
        &self,
        pool: &ResourcePool,
        held: &ResourceReservation,
    ) -> Result<()> {
        match self.events.recv_timeout(Duration::from_secs(5))? {
            WorkerEvent::Waiting => {
                let snapshot = pool.snapshot()?;
                assert_eq!(
                    snapshot.reservations.as_slice(),
                    std::slice::from_ref(held.snapshot())
                );
                assert_eq!(snapshot.cpu_threads, held.snapshot().requested.cpu_threads);
                assert_eq!(
                    snapshot.memory_bytes,
                    held.snapshot().requested.memory_bytes
                );
                Ok(())
            }
            WorkerEvent::Finished(result) => {
                bail!("worker finished before capacity wait: {:?}", result.err())
            }
        }
    }

    pub(super) fn finish(self) -> Result<T> {
        let WorkerEvent::Finished(result) = self.events.recv_timeout(Duration::from_secs(10))?
        else {
            bail!("worker entered an unexpected capacity wait");
        };
        self.thread
            .join()
            .expect("admission fixture worker panicked");
        result
    }
}
