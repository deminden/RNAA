use super::super::cleanup_paths::{self, DirectoryMode};
use super::super::inventory::{PayloadCheck, verify_payload};
use super::*;
use crate::error::Condition;
use crate::filesystem::{recover_move, recover_remove, rename_durable};
use crate::manifest::matches_sha256_checked;
use rnaa_runtime::metrics::{self, Counter};

impl Database {
    pub(super) fn generation_container(
        &self,
        id: &str,
        trash: bool,
        create_parent: bool,
    ) -> Result<PathBuf> {
        cleanup_paths::container(
            self,
            id,
            trash.then_some("trash/generations"),
            if create_parent {
                DirectoryMode::Create
            } else {
                DirectoryMode::Required
            },
        )
    }
    fn validate_container(&self, path: &Path, partial: bool) -> Result<()> {
        for entry in fs::read_dir(path)? {
            let entry = entry?;
            if entry.file_type()?.is_symlink()
                || !matches!(entry.file_name().to_str(), Some("payload" | "seal.json"))
            {
                bail!("generation container has unexpected entries");
            }
        }
        if !partial && (!path.join("payload").is_dir() || !path.join("seal.json").is_file()) {
            bail!("generation container is incomplete");
        }
        Ok(())
    }
    pub(super) fn observe_live_generation<'a>(
        &self,
        graph: &'a Graph,
        id: &str,
    ) -> Result<(Vec<&'a ManifestArtifact>, String)> {
        let seal = &graph.nodes[id];
        let root = self.generation_container(id, false, false)?;
        self.validate_container(&root, false)?;
        let checks = self.job_fence();
        let witness = self
            .verified_seal_witness(seal, &checks)?
            .context("generation seal witness failed verification")?;
        metrics::add(Counter::Sha256Bytes, witness.len() as u64);
        metrics::inc(Counter::WholeFileDigests);
        let sha256 = digest(witness);
        let inventory = self
            .verified_seal_payload(seal, &checks)?
            .context("generation payload or pruning proof failed verification")?;
        let files: Vec<_> = inventory.by_presence(true).collect();
        if let Some(limits) = self.inspection_limits
            && crate::util::json_size_checked(&files, &checks)? > limits.max_json_bytes
        {
            return Err(Condition::ResourceRefused
                .with_message("generation inventory exceeds its admitted encoded-byte limit"));
        }
        checks.poll()?;
        Ok((files, sha256))
    }
    fn verify_retired_files(
        &self,
        seal: &Seal,
        row: &Retirement,
        root: &Path,
        partial: bool,
    ) -> Result<()> {
        self.validate_container(root, partial)?;
        let checks = self.ownership_fence(None);
        let seal_path = root.join("seal.json");
        if (!partial || seal_path.try_exists()?)
            && !matches_sha256_checked(&seal_path, &row.seal_sha256, None, &checks)?
        {
            return Err(
                Condition::InputChanged.with_message("retired generation seal witness changed")
            );
        }
        let mut expected: Vec<ManifestArtifact> =
            serde_json::from_str(&row.payload_inventory_json)?;
        let payload = root.join("payload");
        let original = &seal.head.payload_path;
        for file in &mut expected {
            let relative = Path::new(&file.path).strip_prefix(original)?;
            if original.join(relative).as_os_str() != file.path.as_str() {
                bail!("noncanonical path in retired generation inventory");
            }
            file.path = payload.join(relative).display().to_string();
        }
        if !partial || payload.try_exists()? {
            verify_payload(
                &payload,
                PayloadCheck::Retired { partial },
                self.inspection_limits,
                &expected,
                &checks,
            )?;
        }
        Ok(())
    }
    pub(super) fn mark_generation_trash(
        &self,
        graph: &Graph,
        ids: &[String],
        observed: &BTreeMap<String, (Vec<&ManifestArtifact>, String)>,
        days: u64,
    ) -> Result<Vec<Retirement>> {
        if ids.is_empty() {
            return Ok(Vec::new());
        }
        let now = now_ms()?;
        let deadline = trash_deadline_ms(now, days)?;
        let operation = uuid::Uuid::new_v4().to_string();
        let mut rows = Vec::new();
        for id in ids {
            let seal = &graph.nodes[id];
            let (files, seal_sha256) = &observed[id];
            rows.push(Retirement {
                id: id.clone(),
                state: "TRASHING".into(),
                inventory_sha256: seal_digest(seal)?,
                artifacts_sha256: graph.registry_digests[id].clone(),
                payload_inventory_json: serde_json::to_string(files)?,
                seal_sha256: seal_sha256.clone(),
                operation_id: operation.clone(),
                trashed_at_ms: now,
                purge_after_ms: deadline,
            });
        }
        self.atomic(|db| {
            for row in &rows {
                db.write(|conn| {
                    conn.execute("INSERT INTO generation_retirements(generation_id,project_id,state,inventory_sha256,artifacts_sha256,payload_inventory_json,seal_sha256,operation_id,trashed_at_ms,purge_after_ms) VALUES (?1,?2,'TRASHING',?3,?4,?5,?6,?7,?8,?9)",
                        params![row.id,db.project_id(),row.inventory_sha256,row.artifacts_sha256,row.payload_inventory_json,row.seal_sha256,row.operation_id,row.trashed_at_ms,row.purge_after_ms])?;
                    Ok(())
                })?;
                db.append_event("cleanup",None,"generation retirement marked",serde_json::json!({"generation_id":row.id,"operation_id":operation,"purge_after_ms":deadline}))?;
            }
            Ok(())
        })?;
        Ok(rows)
    }

    pub(super) fn mark_generation_transition(
        &self,
        graph: &Graph,
        rows: &[&Retirement],
        state: &str,
    ) -> Result<Option<String>> {
        if rows.is_empty() {
            return Ok(None);
        }
        for row in rows {
            let root = self.generation_container(&row.id, true, false)?;
            self.verify_retired_files(&graph.nodes[&row.id], row, &root, false)?;
        }
        let operation = uuid::Uuid::new_v4().to_string();
        self.write(|conn| {
            let mut update = conn.prepare_cached(
                "UPDATE generation_retirements SET state=?1,operation_id=?2
                 WHERE project_id=?3 AND generation_id=?4 AND state='TRASHED'",
            )?;
            for row in rows {
                if update.execute(params![state, operation, self.project_id(), row.id])? != 1 {
                    return Err(Condition::InputChanged
                        .with_message("generation retirement changed before marking"));
                }
            }
            Ok(())
        })?;
        Ok(Some(operation))
    }

    pub(super) fn move_generation(
        &self,
        graph: &Graph,
        row: &Retirement,
        restore: bool,
    ) -> Result<()> {
        recover_move(
            &self.generation_container(&row.id, restore, false)?,
            &self.generation_container(&row.id, !restore, true)?,
            |path| self.verify_retired_files(&graph.nodes[&row.id], row, path, false),
            rename_durable,
            "ambiguous generation retirement/restore paths",
        )
    }

    fn complete_retirement_state(&self, row: &Retirement, from: &str, to: &str) -> Result<()> {
        self.write(|conn| {
            if conn.execute_cached(
                "UPDATE generation_retirements SET state=?1
                 WHERE project_id=?2 AND generation_id=?3 AND state=?4",
                params![to, self.project_id(), row.id, from],
            )? != 1
            {
                return Err(Condition::InputChanged
                    .with_message("generation retirement changed before completion"));
            }
            Ok(())
        })
    }

    pub(super) fn finish_generation_trash(&self, graph: &Graph, row: &Retirement) -> Result<()> {
        self.move_generation(graph, row, false)?;
        self.complete_retirement_state(row, "TRASHING", "TRASHED")
    }

    pub(super) fn finish_generation_purge(&self, graph: &Graph, row: &Retirement) -> Result<()> {
        recover_remove(
            &self.generation_container(&row.id, true, false)?,
            |path| self.verify_retired_files(&graph.nodes[&row.id], row, path, true),
            |path| fs::remove_dir_all(path),
        )?;
        self.complete_retirement_state(row, "PURGING", "PURGED")
    }

    pub(super) fn finish_generation_restore(
        &self,
        graph: &Graph,
        rows: &[&Retirement],
        operation: &str,
    ) -> Result<()> {
        for row in rows {
            self.move_generation(graph, row, true)?;
        }
        for row in rows {
            if !self.verify_seal(&graph.nodes[&row.id], &self.ownership_fence(None))? {
                bail!("restored generation or retention evidence failed verification");
            }
        }
        self.write(|conn| {
            if conn.execute_cached(
                "DELETE FROM generation_retirements
                 WHERE project_id=?1 AND state='RESTORING' AND operation_id=?2",
                params![self.project_id(), operation],
            )? != rows.len()
            {
                return Err(Condition::InputChanged
                    .with_message("generation restoration changed before completion"));
            }
            Ok(())
        })
    }

    pub(super) fn recover_retirements(&self) -> Result<()> {
        let pending = self.read_row(
            "SELECT EXISTS(SELECT 1 FROM generation_retirements
             WHERE project_id=?1 AND state NOT IN ('TRASHED','PURGED'))",
            [self.project_id()],
            |row| row.get::<_, bool>(0),
        )?;
        if !pending {
            return Ok(());
        }
        let graph = Graph::capture(self, |_| Ok(()))?;
        let mut restores: BTreeMap<&str, Vec<&Retirement>> = BTreeMap::new();
        for row in graph.retired.values() {
            match row.state.as_str() {
                "TRASHING" => self.finish_generation_trash(&graph, row)?,
                "RESTORING" => restores.entry(&row.operation_id).or_default().push(row),
                "PURGING" => self.finish_generation_purge(&graph, row)?,
                "TRASHED" | "PURGED" => {}
                _ => bail!("unsupported generation retirement state"),
            }
        }
        for (operation, rows) in restores {
            self.finish_generation_restore(&graph, &rows, operation)?;
        }
        Ok(())
    }
}
