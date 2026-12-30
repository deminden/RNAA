use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use crate::generations::{GenerationHead, OutputGroup, SelectedGeneration};

#[derive(Debug, Clone)]
pub struct ProjectPaths {
    generation_pin: Option<std::sync::Arc<crate::generations::GenerationStorePin>>,
    pub root: PathBuf,
    pub db_path: PathBuf,
    pub config_path: PathBuf,
    pub logs_dir: PathBuf,
    pub raw_dir: PathBuf,
    pub quant_dir: PathBuf,
    pub de_dir: PathBuf,
    pub corr_dir: PathBuf,
    pub refs_dir: PathBuf,
    pub manifests_dir: PathBuf,
    pub metadata_dir: PathBuf,
    pub overrides_dir: PathBuf,
    pub support_dir: PathBuf,
    pub trash_dir: PathBuf,
    pub exports_dir: PathBuf,
    pub generations_dir: PathBuf,
    pub transfers_dir: PathBuf,
    corr_manifests: Option<PathBuf>,
    subject_payloads: BTreeMap<&'static str, BTreeMap<String, PathBuf>>,
}

impl ProjectPaths {
    pub fn new(root: impl AsRef<Path>) -> Self {
        let root = root.as_ref().to_path_buf();
        Self {
            generation_pin: None,
            db_path: crate::catalog_home::catalog_path(&root),
            config_path: root.join("rnaa.toml"),
            logs_dir: root.join("logs"),
            raw_dir: root.join("raw"),
            quant_dir: root.join("quant"),
            de_dir: root.join("de"),
            corr_dir: root.join("corr"),
            refs_dir: root.join("refs"),
            manifests_dir: root.join("manifests"),
            metadata_dir: root.join("metadata"),
            overrides_dir: root.join("metadata").join("overrides"),
            support_dir: root.join(".rnaa_support"),
            trash_dir: root.join("trash"),
            exports_dir: root.join("exports"),
            generations_dir: root.join(".rnaa_generations"),
            transfers_dir: root.join(".rnaa_transfers"),
            corr_manifests: None,
            subject_payloads: BTreeMap::new(),
            root,
        }
    }

    pub fn ensure_layout(&self) -> Result<()> {
        for dir in [
            &self.root,
            &self.logs_dir,
            &self.raw_dir,
            &self.quant_dir,
            &self.de_dir,
            &self.corr_dir,
            &self.refs_dir,
            &self.manifests_dir,
            &self.manifests_dir.join("resolve"),
            &self.manifests_dir.join("download"),
            &self.manifests_dir.join("refs"),
            &self.manifests_dir.join("corr"),
            &self.metadata_dir,
            &self.overrides_dir,
            &self.support_dir,
            &self.trash_dir,
            &self.exports_dir,
            &self.generations_dir,
            &self.transfers_dir,
        ] {
            fs::create_dir_all(dir)
                .with_context(|| format!("failed to create {}", dir.display()))?;
        }
        Ok(())
    }

    pub fn samplesheet_path(&self) -> PathBuf {
        self.metadata_dir.join("samplesheet.tsv")
    }

    pub fn samplesheet_schema_path(&self) -> PathBuf {
        self.metadata_dir.join("samplesheet.schema.json")
    }

    pub fn column_map_path(&self) -> PathBuf {
        self.metadata_dir.join("column_map.tsv")
    }

    pub fn raw_run_dir(&self, run: &str) -> PathBuf {
        self.subject_dir(OutputGroup::Download, run)
    }

    /// Extraction outputs have their own producer; archive downloads stay in raw.
    pub fn extract_run_dir(&self, run: &str) -> PathBuf {
        self.subject_dir(OutputGroup::Extract, run)
    }

    pub fn quant_run_dir(&self, run: &str) -> PathBuf {
        self.subject_dir(OutputGroup::Quant, run).join("kallistors")
    }

    pub fn reference_dir(&self, id: &str) -> PathBuf {
        self.subject_dir(OutputGroup::Refs, id)
    }

    pub fn de_project_dir(&self, project_id: &str) -> PathBuf {
        self.de_dir.join(project_id)
    }

    pub fn corr_project_dir(&self, project_id: &str) -> PathBuf {
        self.corr_dir.join(project_id)
    }

    fn subject_dir(&self, group: OutputGroup, id: &str) -> PathBuf {
        let stage = group.as_str();
        let folder = if group == OutputGroup::Download {
            "raw"
        } else {
            stage
        };
        if let Some(payload) = self.subject_payload(stage, id) {
            return payload.join(folder).join(id);
        }
        match group {
            OutputGroup::Download => self.raw_dir.join(id),
            OutputGroup::Quant => self.quant_dir.join(id),
            OutputGroup::Refs => self.refs_dir.join(id),
            _ => self.root.join(folder).join(id),
        }
    }

    fn subject_payload(&self, group: &str, id: &str) -> Option<&PathBuf> {
        self.subject_payloads.get(group)?.get(id)
    }

    pub fn manifest_path(&self, stage: &str, id: &str) -> PathBuf {
        let name = format!("{id}.json");
        match stage {
            "corr" => self.corr_manifests.as_ref().map(|dir| dir.join(&name)),
            "refs" | "download" => self.subject_payload(stage, id).map(|payload| {
                let mut path = payload.clone();
                path.extend(["manifests", stage, &name]);
                path
            }),
            _ => None,
        }
        .unwrap_or_else(|| self.manifests_dir.join(stage).join(name))
    }

    pub fn with_generation_heads(&self, db: &crate::Database) -> Result<Self> {
        self.with_catalog_heads(db, || db.generation_heads())
    }

    /// Pin the project and apply only the generation paths already selected by the caller.
    pub fn with_generation_selection<'a>(
        &self,
        heads: impl IntoIterator<Item = &'a GenerationHead>,
    ) -> Result<Self> {
        let mut paths = Self::new(&self.root).pin_generation_store()?;
        paths.apply_generations(heads)?;
        Ok(paths)
    }

    /// Resolve count paths for a bounded set of analysis inputs under one pin.
    pub fn with_count_paths<'a>(
        &self,
        db: &crate::Database,
        runs: impl IntoIterator<Item = &'a str>,
    ) -> Result<Self> {
        self.with_catalog_heads(db, || {
            db.generation_heads_for_subjects(OutputGroup::Quant, runs)
        })
    }

    /// Resolve one run's count paths and binding from the same pinned selection.
    pub fn with_count_selection(
        &self,
        db: &crate::Database,
        run: &str,
    ) -> Result<(Self, Option<SelectedGeneration>)> {
        let mut paths = Self::new(&self.root).pin_generation_store()?;
        let selected = db.selected_count_for_paths(run)?;
        paths.apply_catalog_heads(db, selected.iter().map(SelectedGeneration::head))?;
        Ok((paths, selected))
    }

    fn with_catalog_heads(
        &self,
        db: &crate::Database,
        select: impl FnOnce() -> Result<Vec<GenerationHead>>,
    ) -> Result<Self> {
        let mut paths = Self::new(&self.root).pin_generation_store()?;
        paths.apply_catalog_heads(db, &select()?)?;
        Ok(paths)
    }

    fn apply_catalog_heads<'a>(
        &mut self,
        db: &crate::Database,
        heads: impl IntoIterator<Item = &'a GenerationHead>,
    ) -> Result<()> {
        if self.db_path == db.path() {
            // The selected catalog checked retirement in the same read as the heads.
            for head in heads {
                self.apply_generation(head);
            }
        } else {
            self.apply_generations(heads)?;
        }
        Ok(())
    }

    pub fn download_transfer_dir(&self, run: &str, request: &str) -> PathBuf {
        self.transfers_dir.join("download").join(request).join(run)
    }

    fn pin_generation_store(mut self) -> Result<Self> {
        if self.generation_pin.is_none() {
            self.generation_pin = Some(crate::generations::GenerationStorePin::acquire(
                &self.db_path,
                &crate::Fence::never(),
            )?);
        }
        Ok(self)
    }
    pub(crate) fn for_generation(&self, head: &GenerationHead) -> Result<Self> {
        let mut paths = self.clone().pin_generation_store()?;
        paths.apply_generations([head])?;
        Ok(paths)
    }

    fn apply_generations<'a>(
        &mut self,
        heads: impl IntoIterator<Item = &'a GenerationHead>,
    ) -> Result<()> {
        let mut heads = heads.into_iter().peekable();
        if heads.peek().is_none() {
            return Ok(());
        }
        let connection = crate::db::Connection::open_with_flags(
            &self.db_path,
            rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY,
        )?;
        for head in heads {
            anyhow::ensure!(
                !crate::Database::generation_retired_in(&connection, &head.generation_id)?,
                "generation is retired; restore it before opening its paths"
            );
            self.apply_generation(head);
        }
        Ok(())
    }

    fn apply_generation(&mut self, head: &GenerationHead) {
        let group = head.output_group.as_str();
        let payload = &head.payload_path;
        match head.output_group {
            OutputGroup::Refs
            | OutputGroup::Download
            | OutputGroup::Extract
            | OutputGroup::Quant => {
                self.subject_payloads
                    .entry(group)
                    .or_default()
                    .insert(head.subject.clone(), payload.clone());
            }
            OutputGroup::Preprocess => {}
            OutputGroup::De => self.de_dir = payload.join(group),
            OutputGroup::Corr => {
                self.corr_dir = payload.join(group);
                self.corr_manifests = Some(payload.join("manifests").join(group));
            }
        }
    }
}
