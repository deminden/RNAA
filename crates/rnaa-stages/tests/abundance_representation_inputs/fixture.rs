#[path = "producer.rs"]
mod producer;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig,
    generations::representations::{
        RepresentationReadOutcome, RepresentationReadPlan, RepresentationReadView,
    },
    resources::{
        DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
    },
    shared_store::SharedStore,
};
use rnaa_stages::{
    abundance_source::{AbundanceSource, AbundanceSources},
    format_conversion::{TextInspection, TextLayout, projection},
};
use std::{fs, path::PathBuf, sync::Arc};

pub struct Fixture {
    pub root: tempfile::TempDir,
    pub db: Database,
    pub inputs: Vec<ManifestArtifact>,
    pub choices: Vec<RepresentationReadPlan>,
    pub mapping: PathBuf,
    pub resources: ExecutionResources,
}
pub struct Sources<'a> {
    inputs: &'a [ManifestArtifact],
    views: Vec<&'a RepresentationReadView<'a>>,
}
impl AbundanceSources for Sources<'_> {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>> {
        if !self.inputs.contains(logical) {
            bail!("unknown original abundance witness");
        }
        let view = self
            .views
            .iter()
            .find(|view| view.original().path == logical.path)
            .context("mandatory converted abundance missing")?;
        Ok(AbundanceSource::Converted { logical, view })
    }
}
impl Fixture {
    pub fn new(shared: bool, runs: usize) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let limits = ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 2,
            memory_mb: 1024,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        };
        let resources = ExecutionResources::open(
            &limits,
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: "abundance-reader-fixture".into(),
                stage: "abundance-reader".into(),
                run_accession: None,
            },
        )?;
        let values = [
            [(100, "0.25", "1"), (200, "1.25", "1"), (100, "10", "1")],
            [(50, "0.25", "1"), (300, "0.75", "1"), (200, "20", "1")],
            [
                (100, "5", "181818.18181818182"),
                (200, "5", "90909.09090909091"),
                (150, "30", "727272.7272727273"),
            ],
        ];
        let mut inputs = Vec::new();
        for (index, rows) in values.iter().take(runs).enumerate() {
            let run = format!("R{}", index + 1);
            let mut text = String::from("target_id\tlength\teff_length\test_counts\ttpm\n");
            for (tx, (length, counts, tpm)) in rows.iter().enumerate() {
                text.push_str(&format!("t{}\t1000\t{length}\t{counts}\t{tpm}\n", tx + 1));
            }
            text.push_str("\"tζ\"\"4\"\t1000\t100\t-0\t-0\n");
            let (head, original) = producer::publish(&db, &run, &text)?;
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
                .context("conversion busy")?;
            let source = session.source(
                &head.generation_id,
                std::path::Path::new(&original.path),
                &|| Ok(()),
            )?;
            let inspection = TextInspection::capture(
                &original,
                TextLayout::Plain,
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
                drop(db.share_representation(
                    published.operation_id(),
                    store.root(),
                    &limits,
                    &|| Ok(()),
                )?);
            }
            inputs.push(ManifestArtifact {
                kind: format!("ABUNDANCE:{run}"),
                ..original
            });
        }
        let mapping = root.path().join("mapping.tsv");
        fs::write(
            &mapping,
            "transcript_id\tgene_id\nt1\tG1\nt2\tG1\nt3\tG2\n\"tζ\"\"4\"\tZERO\n",
        )?;
        inputs.push(ManifestArtifact::snapshot("TX2GENE", &mapping)?);
        let metadata = db
            .representation_read_metadata_plan()?
            .context("metadata missing")?;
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
        let reader = db
            .representation_read_session(metadata, Arc::new(work), &|| Ok(()))?
            .context("reader busy")?;
        let choices = inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
            .map(|input| {
                reader
                    .plan_selection_for_path(std::path::Path::new(&input.path), &|| Ok(()))?
                    .context("conversion missing")
            })
            .collect::<Result<Vec<_>>>()?;
        drop(reader);
        Ok(Self {
            root,
            db,
            inputs,
            choices,
            mapping,
            resources,
        })
    }
    pub fn request(&self) -> Result<ResourceRequest> {
        let mut request = ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 128 * 1024 * 1024,
            disks: vec![DiskRequest {
                path: std::env::temp_dir(),
                bytes: 8 * 1024 * 1024,
            }],
        };
        for choice in &self.choices {
            let decoder = projection::request(choice)?;
            request.memory_bytes = request
                .memory_bytes
                .checked_add(decoder.memory_bytes)
                .context("fixture memory overflow")?;
            request.disks.extend(decoder.disks);
        }
        Ok(request)
    }
    pub fn with_sources<T>(
        &self,
        request: ResourceRequest,
        run: impl FnOnce(&Sources<'_>) -> Result<T>,
    ) -> Result<T> {
        let metadata = self
            .db
            .representation_read_metadata_plan()?
            .context("metadata missing")?;
        let work = self
            .resources
            .reserve("consume", metadata.with_work(request)?, &|| Ok(()))?;
        let reader = self
            .db
            .representation_read_session(metadata, Arc::new(work), &|| Ok(()))?
            .context("reader busy")?;
        let views = self
            .choices
            .iter()
            .map(|choice| match reader.select_plan(choice, &|| Ok(()))? {
                RepresentationReadOutcome::Ready(view) => Ok(view),
                _ => bail!("required abundance unavailable"),
            })
            .collect::<Result<Vec<_>>>()?;
        let result = run(&Sources {
            inputs: &self.inputs,
            views: views.iter().map(|view| &**view).collect(),
        })?;
        for view in &views {
            view.verify(&|| Ok(()))?;
        }
        Ok(result)
    }
}
