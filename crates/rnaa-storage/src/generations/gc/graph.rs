use super::*;
use crate::Fence;
use crate::error::Condition;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub(super) struct Graph {
    pub nodes: BTreeMap<String, Seal>,
    pub registry_digests: BTreeMap<String, String>,
    pub edges: BTreeMap<String, BTreeSet<String>>,
    pub roots: BTreeMap<String, BTreeSet<String>>,
    pub retired: BTreeMap<String, Retirement>,
    pub unresolved_retained_inputs: bool,
}
impl Graph {
    pub fn capture(
        db: &Database,
        mut observe_path: impl FnMut(&str) -> Result<()>,
    ) -> Result<Self> {
        let mut graph = Self::committed(db)?;
        graph.add_catalog_roots(db)?;
        graph.protect_artifact_paths(db, &mut observe_path)?;
        graph.protect_qc_evidence(db)?;
        graph.add_pruning_edges(db, &mut observe_path)?;
        graph.protect_file_trash(db)?;
        graph.protect_retained_inputs(db, observe_path)?;
        Ok(graph)
    }

    fn committed(db: &Database) -> Result<Self> {
        let mut graph = Self {
            nodes: BTreeMap::new(),
            registry_digests: BTreeMap::new(),
            edges: BTreeMap::new(),
            roots: BTreeMap::new(),
            retired: Retirement::all(db)?,
            unresolved_retained_inputs: false,
        };
        db.read(|conn| {
            let mut query = conn.prepare(
                "SELECT generation_id,output_group,subject,inventory_json,artifacts_json
                 FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
            )?;
            let mut rows = query.query([db.project_id()])?;
            while let Some(row) = rows.next()? {
                let seal = db.decode_seal_row(row)?;
                let id = &seal.head.generation_id;
                let registry = db.inspection_str(row, 4)?;
                let artifacts: Vec<ArtifactRecord> = serde_json::from_str(registry)?;
                if artifacts.is_empty()
                    || db
                        .mismatched_output(&seal, &artifacts, &Fence::never())?
                        .is_some()
                {
                    return Err(Condition::InputChanged
                        .with_message(format_args!("generation registry is invalid: {id}")));
                }
                graph.registry_digests.insert(id.clone(), digest(registry));
                graph.nodes.insert(id.clone(), seal);
            }
            Ok(())
        })?;
        for (id, seal) in &graph.nodes {
            if !db.lineage_matches_catalog(seal)? {
                return Err(Condition::InputChanged
                    .with_message(format_args!("generation lineage catalog is invalid: {id}")));
            }
            graph.edges.insert(
                id.clone(),
                seal.dependencies
                    .iter()
                    .map(|edge| edge.producer_generation_id.clone())
                    .collect(),
            );
        }
        for retired in graph.retired.values() {
            retired.verify_catalog(&graph)?;
        }
        Ok(graph)
    }

    fn add_catalog_roots(&mut self, db: &Database) -> Result<()> {
        db.read(|conn| {
            let mut query = conn.prepare(
                "SELECT generation_id,output_group,subject FROM generation_heads WHERE project_id=?1",
            )?;
            let mut rows = query.query([db.project_id()])?;
            while let Some(row) = rows.next()? {
                let id = db.inspection_str(row, 0)?;
                let group = db.inspection_str(row, 1)?;
                let subject = db.inspection_str(row, 2)?;
                if !self.nodes.get(id).is_some_and(|seal| {
                    seal.head.output_group.as_str() == group && seal.head.subject == subject
                }) {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "selected generation is incomplete or belongs to another output: {id}"
                    )));
                }
                self.root(id, "current_head")?;
            }
            Ok(())
        })?;
        if let Some(selection) = db.selected_reference()? {
            self.root(&selection.generation.generation_id, "selected_reference")?;
        }
        let kept: Vec<_> = db.read(|conn| {
            conn.query_collect(
                "SELECT generation_id,label FROM generation_keeps",
                [],
                |row| Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?)),
            )
        })?;
        for (id, label) in kept {
            self.root(&id, &format!("keep:{label}"))?;
        }
        Ok(())
    }

    fn protect_artifact_paths(
        &mut self,
        db: &Database,
        mut observe_path: impl FnMut(&str) -> Result<()>,
    ) -> Result<()> {
        let owners = self
            .nodes
            .iter()
            .flat_map(|(id, seal)| {
                seal.files
                    .iter()
                    .map(move |file| (file.path.as_str(), id.as_str()))
            })
            .collect::<BTreeMap<_, _>>();
        let managed = db.canonical_project_root()?.join(".rnaa_generations");
        // A recorded external source can be retargeted to a managed payload after
        // publication. Protect its present alias target without inventing a new
        // historical producer edge or changing the consumer's immutable lineage.
        for (id, seal) in &self.nodes {
            for input in &seal.inputs {
                observe_path(&input.path)?;
                let canonical = super::super::canonical_missing_path(Path::new(&input.path))?;
                if canonical != Path::new(&input.path) && canonical.starts_with(&managed) {
                    let owner = owners
                        .get(canonical.to_string_lossy().as_ref())
                        .context("recorded source alias points to a managed path without committed ownership")?;
                    self.edges
                        .entry(id.clone())
                        .or_default()
                        .insert((*owner).into());
                }
            }
        }
        db.read(|conn| {
            let mut query = conn.prepare("SELECT path FROM artifacts WHERE project_id=?1")?;
            let mut rows = query.query([db.project_id()])?;
            while let Some(row) = rows.next()? {
                let path = db.inspection_str(row, 0)?;
                let canonical = super::super::canonical_missing_path(Path::new(path))?;
                if let Some(&id) = owners.get(canonical.to_string_lossy().as_ref()) {
                    self.roots
                        .entry(id.into())
                        .or_default()
                        .insert("active_artifact".into());
                } else if canonical.starts_with(&managed) {
                    bail!("active managed artifact has no generation owner: {path}");
                }
            }
            Ok(())
        })
    }

    fn protect_qc_evidence(&mut self, db: &Database) -> Result<()> {
        for decision in db.current_eligibilities()? {
            if let Some(id) = decision
                .descriptor
                .evidence
                .and_then(|evidence| evidence.producer_generation)
            {
                self.root(&id, "qc_evidence")?;
            }
        }
        Ok(())
    }

    fn add_pruning_edges(
        &mut self,
        db: &Database,
        mut observe_path: impl FnMut(&str) -> Result<()>,
    ) -> Result<()> {
        let binding_ids: Vec<_> = db.read(|conn| {
            conn.query_collect(
                "SELECT binding_id FROM generation_input_bindings WHERE project_id=?1",
                [db.project_id()],
                |row| Ok(row.get::<_, String>(0)?),
            )
        })?;
        let mut bindings = BTreeMap::new();
        for id in binding_ids {
            let binding = db
                .read_binding_receipt(&id)?
                .context("cleanup input binding disappeared")?;
            db.binding_consumer(&binding)?;
            for input in &binding.inputs {
                observe_path(&input.path)?;
            }
            for edge in &binding.dependencies {
                self.edge(&binding.generation_id, &edge.producer_generation_id)?;
            }
            bindings.insert(id, binding.generation_id);
        }
        let pruning: Vec<(String, String)> = db.read(|conn| {
            conn.query_collect(
                "SELECT producer_generation_id,consumer_generation_id
                 FROM generation_pruned_files WHERE project_id=?1",
                [db.project_id()],
                |row| Ok((row.get(0)?, row.get(1)?)),
            )
        })?;
        for (producer, consumer) in pruning {
            self.edge(&producer, &consumer)?;
        }
        let binding_pruning: Vec<_> = db.read(|conn| {
            conn.query_collect(
                "SELECT producer_generation_id,binding_id FROM generation_binding_pruning",
                [],
                |row| Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?)),
            )
        })?;
        for (producer, binding) in binding_pruning {
            self.edge(
                &producer,
                bindings
                    .get(&binding)
                    .context("pruning binding is missing")?,
            )?;
        }
        Ok(())
    }

    fn protect_file_trash(&mut self, db: &Database) -> Result<()> {
        for link in db.file_trash_generation_links()? {
            if link.restorable {
                self.root(&link.consumer, "restorable_file_trash")?;
                if let Some(producer) = &link.producer {
                    self.root(producer, "restorable_file_trash")?;
                }
            }
            if link.absence {
                self.root(&link.consumer, "file_trash_input_proof")?;
                if let Some(producer) = &link.producer {
                    self.edge(producer, &link.consumer)?;
                }
            }
        }
        Ok(())
    }

    fn protect_retained_inputs(
        &mut self,
        db: &Database,
        mut observe_path: impl FnMut(&str) -> Result<()>,
    ) -> Result<()> {
        let retained = db.read(|conn| {
            let mut query = conn.prepare(
                "SELECT generation_sha256,path FROM retained_inputs WHERE project_id=?1",
            )?;
            let mut rows = query.query([db.project_id()])?;
            let mut retained = BTreeSet::new();
            while let Some(row) = rows.next()? {
                observe_path(db.inspection_str(row, 1)?)?;
                retained.insert(db.inspection_str(row, 0)?.to_owned());
            }
            Ok(retained)
        })?;
        let mut resolved = BTreeSet::new();
        for (id, seal) in &self.nodes {
            if let Some(digest) = super::super::quant_manifest_digest(seal)
                && retained.contains(digest)
            {
                resolved.insert(digest);
                self.roots
                    .entry(id.clone())
                    .or_default()
                    .insert("retained_input_proof".into());
            }
        }
        self.unresolved_retained_inputs = resolved.len() < retained.len();
        if self.unresolved_retained_inputs {
            for id in self.nodes.keys() {
                if self.retired.get(id).is_none_or(|row| row.state != "PURGED") {
                    self.roots
                        .entry(id.clone())
                        .or_default()
                        .insert("unresolved_retained_inputs".into());
                }
            }
        }
        Ok(())
    }

    fn root(&mut self, id: &str, reason: &str) -> Result<()> {
        if !self.nodes.contains_key(id) {
            bail!("cleanup root has no committed generation: {id}");
        }
        self.roots
            .entry(id.into())
            .or_default()
            .insert(reason.into());
        Ok(())
    }
    fn edge(&mut self, from: &str, to: &str) -> Result<()> {
        if !self.nodes.contains_key(from) || !self.nodes.contains_key(to) {
            bail!("cleanup dependency has no committed generation");
        }
        self.edges.entry(from.into()).or_default().insert(to.into());
        Ok(())
    }

    pub fn expired_unprotected_trash(&self, now_ms: i64) -> BTreeSet<String> {
        let expired = self
            .retired
            .iter()
            .filter(|(_, row)| row.state == "TRASHED" && row.purge_after_ms <= now_ms)
            .map(|(id, _)| id.clone())
            .collect::<BTreeSet<_>>();
        let retained = self.nodes.keys().filter(|id| {
            !expired.contains(*id)
                && self
                    .retired
                    .get(*id)
                    .is_none_or(|row| row.state != "PURGED")
        });
        let protected = self.closure(retained.chain(self.roots.keys()).cloned());
        &expired - &protected
    }

    pub fn closure(&self, roots: impl IntoIterator<Item = String>) -> BTreeSet<String> {
        let mut visited = BTreeSet::new();
        let mut pending = VecDeque::from_iter(roots);
        while let Some(id) = pending.pop_front() {
            if visited.insert(id.clone()) {
                pending.extend(self.edges.get(&id).into_iter().flatten().cloned());
            }
        }
        visited
    }
}
