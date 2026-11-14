#[path = "producer.rs"]
mod producer;
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig,
    generations::representations::{
        RepresentationReadOutcome, RepresentationReadPlan, RepresentationReadSession,
        RepresentationReadView,
    },
    resources::{
        DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
    },
    shared_store::SharedStore,
};
use rnaa_stages::format_conversion::{TextInspection, TextLayout};
use std::{fs, path::PathBuf, sync::Arc};

pub const PLAIN: &str = "gene_id\tS1\tS2\tS3\tS4\n\"g\tλ\"\t1e-300\t-0\t3\t4\nb\t0\t1\t9\t10\n\"d\nquoted\"\t1\t3\t5\t7\n";
const ANNOTATED: &str = "gene_id\tgene_symbol\tgene_biotype\tS1\tS2\tS3\tS4\n\"g\tλ\"\t\"symbol\"\"1\"\tprotein\t1e-300\t-0\t3\t4\nb\t\tother\t0\t1\t9\t10\n\"d\nquoted\"\tname\tprotein\t1\t3\t5\t7\n";

pub struct Fixture {
    pub root: tempfile::TempDir,
    pub db: Database,
    pub original: ManifestArtifact,
    pub plain: PathBuf,
    pub sheet: PathBuf,
    pub choice: RepresentationReadPlan,
    pub resources: ExecutionResources,
}
impl Fixture {
    pub fn new(annotated: bool, shared: bool) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let (head, original) =
            producer::publish(&db, annotated, if annotated { ANNOTATED } else { PLAIN })?;
        let resources = ExecutionResources::open(
            &ResourceConfig {
                pool_root: root.path().join("pool").display().to_string(),
                cpu_threads: 2,
                memory_mb: 1024,
                disk_headroom_mb: 0,
                wait_seconds: 1,
            },
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: "scientific-representation-input-test".into(),
                stage: "scientific-representation-input".into(),
                run_accession: None,
            },
        )?;
        let staging = tempfile::tempdir_in(root.path())?;
        let metadata = db.representation_metadata_plan()?;
        let work = resources.reserve(
            "convert",
            metadata.with_publication_work(
                ResourceRequest {
                    cpu_threads: 1,
                    memory_bytes: 256 * 1024 * 1024,
                    disks: vec![
                        DiskRequest {
                            path: std::env::temp_dir(),
                            bytes: 8 * 1024 * 1024,
                        },
                        DiskRequest {
                            path: staging.path().into(),
                            bytes: 8 * 1024 * 1024,
                        },
                    ],
                },
                root.path(),
                head.payload_path.parent().unwrap(),
                8 * 1024 * 1024,
            )?,
            &|| Ok(()),
        )?;
        let session = db
            .representation_session(metadata, Arc::new(work))?
            .context("fixture conversion busy")?;
        let source = session.source(
            &head.generation_id,
            std::path::Path::new(&original.path),
            &|| Ok(()),
        )?;
        let layout = if annotated {
            TextLayout::GeneAnnotations
        } else {
            TextLayout::Plain
        };
        let inspection = TextInspection::capture(
            &original,
            layout,
            session.work_for(TextInspection::request(&original)?)?,
            root.path(),
            &|| Ok(()),
        )?;
        let plan = inspection.plan(
            session.work_for(inspection.planning_request()?)?,
            root.path(),
            &|| Ok(()),
        )?;
        let converted = plan.convert(
            session.work_for(plan.request(staging.path())?)?,
            root.path(),
            staging.path(),
            &|| Ok(()),
        )?;
        let published = source.publish_verified(&converted, &|| Ok(()))?;
        drop(converted);
        drop(source);
        drop(session);
        drop(staging);
        if shared {
            let store = SharedStore::open(&root.path().join("shared"))?;
            let config = ResourceConfig {
                pool_root: root.path().join("pool").display().to_string(),
                cpu_threads: 2,
                memory_mb: 1024,
                disk_headroom_mb: 0,
                wait_seconds: 1,
            };
            drop(db.share_representation(
                published.operation_id(),
                store.root(),
                &config,
                &|| Ok(()),
            )?);
        }
        let plain = root.path().join("comparison.tsv");
        let sheet = root.path().join("samples.tsv");
        fs::write(&plain, PLAIN)?;
        fs::write(&sheet, "sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n")?;
        let metadata = db
            .representation_read_metadata_plan()?
            .context("fixture metadata missing")?;
        let work = resources.reserve(
            "choose",
            metadata.with_work(ResourceRequest {
                cpu_threads: 1,
                disks: vec![DiskRequest {
                    path: root.path().into(),
                    bytes: 64 * 1024,
                }],
                ..Default::default()
            })?,
            &|| Ok(()),
        )?;
        let session = db
            .representation_read_session(metadata, Arc::new(work), &|| Ok(()))?
            .context("fixture reader busy")?;
        let choice = session
            .plan_selection(&head.generation_id, &original, &|| Ok(()))?
            .context("fixture conversion not selected")?;
        drop(session);
        Ok(Self {
            root,
            db,
            original,
            plain,
            sheet,
            choice,
            resources,
        })
    }
    pub fn reader(&self, request: ResourceRequest) -> Result<RepresentationReadSession> {
        let metadata = self
            .db
            .representation_read_metadata_plan()?
            .context("fixture metadata missing")?;
        let work =
            self.resources
                .reserve("scientific-read", metadata.with_work(request)?, &|| Ok(()))?;
        self.db
            .representation_read_session(metadata, Arc::new(work), &|| Ok(()))?
            .context("fixture reader busy")
    }
    pub fn with_view<T>(
        &self,
        request: ResourceRequest,
        run: impl FnOnce(&RepresentationReadView<'_>) -> Result<T>,
    ) -> Result<T> {
        let session = self.reader(request)?;
        let RepresentationReadOutcome::Ready(view) =
            session.select_plan(&self.choice, &|| Ok(()))?
        else {
            anyhow::bail!("fixture blob busy")
        };
        run(&view)
    }
}
