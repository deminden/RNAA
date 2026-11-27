//! Exact immutable producer edges, kept distinct from external source witnesses.
use super::{GenerationHead, Seal};
use crate::error::{Condition, condition, tag};
use crate::{Database, ManifestArtifact};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};

const CATALOG_BATCH: usize = 256;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GenerationDependency {
    pub producer_generation_id: String,
    pub producer_seal_sha256: String,
    pub input: ManifestArtifact,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GenerationLineage {
    pub schema_version: u32,
    pub recorded: bool,
    pub source: String,
    pub head: GenerationHead,
    pub dependencies: Vec<GenerationDependency>,
    pub external_inputs: Vec<ManifestArtifact>,
}

impl Database {
    pub fn committed_generation_head(&self, id: &str) -> Result<Option<GenerationHead>> {
        Ok(self.committed_seal(id)?.map(|seal| seal.head))
    }
    pub(super) fn resolve_generation_dependencies(
        &self,
        inputs: &[ManifestArtifact],
        own_payload: &Path,
    ) -> Result<Vec<GenerationDependency>> {
        let mut producers = BTreeMap::<String, Vec<&ManifestArtifact>>::new();
        let mut seen = BTreeSet::new();
        let managed = |path: &Path| {
            path.components()
                .any(|part| part.as_os_str() == ".rnaa_generations")
        };
        for input in inputs {
            self.check_job()?;
            let path = Path::new(&input.path);
            if path.exists()
                && let canonical = fs::canonicalize(path)?
                && managed(&canonical)
                && canonical != path
            {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "managed generation inputs must use their sealed canonical paths: {}",
                    input.path
                )));
            }
            if !seen.insert((&input.kind, &input.path)) {
                bail!("duplicate generation input role/path");
            }
        }
        for (input, owner) in inputs.iter().zip(self.input_owners(inputs)?) {
            let path = Path::new(&input.path);
            if let Some(owner) = owner {
                producers.entry(owner).or_default().push(input);
            } else if managed(path) && !path.starts_with(own_payload) {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "generation input lacks a committed producer: {}",
                    input.path
                )));
            }
        }
        let mut dependencies = Vec::new();
        for (owner, inputs) in producers {
            self.check_job()?;
            let producer = self
                .committed_seal(&owner)?
                .context("generation input producer disappeared")?;
            let digest = seal_digest(&producer)?;
            for input in inputs {
                if !producer
                    .files
                    .iter()
                    .any(|file| file.same_file_identity(input))
                {
                    bail!("producer inventory differs from its indexed input");
                }
                dependencies.push(GenerationDependency {
                    producer_generation_id: owner.clone(),
                    producer_seal_sha256: digest.clone(),
                    input: input.clone(),
                });
            }
        }
        dependencies.sort_by(|a, b| {
            (&a.producer_generation_id, &a.input.kind, &a.input.path).cmp(&(
                &b.producer_generation_id,
                &b.input.kind,
                &b.input.path,
            ))
        });
        Ok(dependencies)
    }

    fn input_owners(&self, inputs: &[ManifestArtifact]) -> Result<Vec<Option<String>>> {
        let mut owners = vec![None; inputs.len()];
        for (batch, owners) in inputs
            .chunks(CATALOG_BATCH)
            .zip(owners.chunks_mut(CATALOG_BATCH))
        {
            self.check_job()?;
            let files = batch
                .iter()
                .map(indexed_input)
                .collect::<Result<Vec<_>>>()?;
            self.read(|conn| {
                let mut query = conn.prepare_cached(
                "SELECT input.key, f.generation_id FROM json_each(?2) AS input
                 CROSS JOIN generation_files f ON f.path=json_extract(input.value,'$[0]')
                    AND f.sha256=json_extract(input.value,'$[1]') AND f.bytes=json_extract(input.value,'$[2]')
                 CROSS JOIN artifact_generations g ON g.generation_id=f.generation_id
                 WHERE g.project_id=?1 AND g.state='COMMITTED'
                   AND NOT EXISTS(SELECT 1 FROM generation_retirements r WHERE r.generation_id=g.generation_id)",
                )?;
                let mut rows = query.query(params![self.project_id(), serde_json::to_string(&files)?])?;
                while let Some(row) = rows.next()? {
                    let index = row.get::<_, u32>(0)? as usize;
                    if owners[index].replace(row.get(1)?).is_some() {
                        bail!("generation input has ambiguous producer ownership");
                    }
                }
                Ok(())
            })?;
        }
        Ok(owners)
    }

    pub(super) fn verify_dependency_catalog(
        &self,
        dependencies: &[GenerationDependency],
    ) -> Result<()> {
        if dependencies.is_empty() {
            return Ok(());
        }
        self.read(|conn| {
            // Match the indexed files first and return each producer seal once.
            let mut query = conn.prepare_cached(
                "SELECT g.generation_id, g.inventory_json FROM json_each(?2) AS producer
                 CROSS JOIN artifact_generations g ON g.generation_id=producer.key
                 WHERE g.project_id=?1 AND g.state='COMMITTED'
                 AND NOT EXISTS (SELECT 1 FROM json_each(producer.value,'$[1]') AS input
                    WHERE NOT EXISTS (SELECT 1 FROM generation_files f
                        WHERE f.generation_id=g.generation_id
                        AND f.path=json_extract(input.value,'$[0]')
                        AND f.sha256=json_extract(input.value,'$[1]')
                        AND f.bytes=json_extract(input.value,'$[2]')))",
            )?;
            for batch in dependencies.chunks(CATALOG_BATCH) {
                let mut requested = BTreeMap::new();
                for edge in batch {
                    let fingerprint = edge.producer_seal_sha256.as_str();
                    let (digest, files) = requested
                        .entry(edge.producer_generation_id.as_str())
                        .or_insert_with(|| (fingerprint, Vec::new()));
                    if *digest != fingerprint {
                        bail!("generation dependency seal changed or has unsupported lineage");
                    }
                    files.push(indexed_input(&edge.input)?);
                }
                let mut rows = query.query(params![
                    self.project_id(),
                    serde_json::to_string(&requested)?
                ])?;
                let mut verified = 0;
                while let Some(row) = rows.next()? {
                    let id = self.inspection_str(row, 0)?;
                    let producer: Seal = serde_json::from_str(self.inspection_str(row, 1)?)?;
                    if producer.lineage_version != 1 || requested[id].0 != seal_digest(&producer)? {
                        bail!("generation dependency seal changed or has unsupported lineage");
                    }
                    verified += 1;
                }
                if verified != requested.len() {
                    bail!("generation dependency changed before publication");
                }
            }
            Ok(())
        })
    }

    pub(super) fn lineage_matches_catalog(&self, seal: &Seal) -> Result<bool> {
        let mut expected = seal.files.iter().collect::<Vec<_>>();
        expected.sort_by(|a, b| a.path.cmp(&b.path));
        let matches = self.read(|conn| {
            let mut query = conn.prepare("SELECT path,sha256,bytes FROM generation_files WHERE generation_id=?1 ORDER BY path")?;
            let mut rows = query.query([&seal.head.generation_id])?;
            for file in expected {
                let Some(row) = rows.next()? else { return Ok(false); };
                if self.inspection_str(row,0)? != file.path
                    || self.inspection_str(row,1)? != file.checksum
                    || row.get::<_,i64>(2)? != i64::try_from(file.bytes)? { return Ok(false); }
            }
            Ok(rows.next()?.is_none())
        })?;
        if !matches {
            return Ok(false);
        }
        let lineage = self.dependencies_match_catalog(seal).and_then(|matches| {
            if !matches {
                return Ok(false);
            }
            self.verify_dependency_catalog(&seal.dependencies)?;
            Ok(seal.dependencies.iter().all(|dependency| {
                seal.inputs.contains(&dependency.input)
                    && dependency.producer_generation_id != seal.head.generation_id
            }))
        });
        if let Err(error) = &lineage
            && !matches!(
                condition(error),
                Some(Condition::ResourceRefused | Condition::Cancelled)
            )
        {
            return Ok(false);
        }
        lineage
    }

    fn dependencies_match_catalog(&self, seal: &Seal) -> Result<bool> {
        self.read(|conn| {
            let mut query = conn.prepare("SELECT producer_generation_id,artifact_json,role,path,producer_seal_sha256 FROM generation_dependencies WHERE consumer_generation_id=?1 ORDER BY producer_generation_id,role,path")?;
            let mut rows = query.query([&seal.head.generation_id])?;
            let mut total = 0_u64;
            let mut expected = seal.dependencies.iter();
            let mut matches = true;
            let mut count = 0_u64;
            while let Some(row) = rows.next()? {
                let producer = self.inspection_str(row,0)?;
                let json = self.inspection_str(row,1)?;
                let role = self.inspection_str(row,2)?;
                let path = self.inspection_str(row,3)?;
                let digest = self.inspection_str(row,4)?;
                total = total.checked_add((producer.len()+json.len()+role.len()+path.len()+digest.len()) as u64)
                    .context("dependency inspection size overflow")?;
                if self.inspection_limits.is_some_and(|limits| total > limits.max_json_bytes
                    || count >= limits.max_tree_entries) {
                    return Err(tag(
                        anyhow::anyhow!("generation dependencies exceed admitted inspection limits"),
                        Condition::ResourceRefused,
                    ));
                }
                let input: ManifestArtifact = serde_json::from_str(json)?;
                if input.kind != role || input.path != path { bail!("generation dependency index differs from its input witness"); }
                matches &= expected.next().is_some_and(|edge| {
                    edge.producer_generation_id == producer && edge.producer_seal_sha256 == digest && edge.input == input
                });
                count += 1;
            }
            Ok(matches && expected.next().is_none())
        })
    }

    pub fn generation_lineage(&self, head: &GenerationHead) -> Result<GenerationLineage> {
        let seal = self
            .committed_seal(&head.generation_id)?
            .context("generation is not committed in this project")?;
        if seal.head != *head || !self.lineage_matches_catalog(&seal)? {
            bail!("generation lineage does not match its sealed catalog");
        }
        let external_inputs = seal
            .inputs
            .into_iter()
            .filter(|input| {
                !Path::new(&input.path).starts_with(&head.payload_path)
                    && !seal
                        .dependencies
                        .iter()
                        .any(|dependency| dependency.input == *input)
            })
            .collect();
        Ok(GenerationLineage {
            schema_version: 1,
            recorded: true,
            source: "native".into(),
            head: seal.head,
            dependencies: seal.dependencies,
            external_inputs,
        })
    }
}
fn indexed_input(file: &ManifestArtifact) -> Result<(&str, &str, i64)> {
    Ok((&file.path, &file.checksum, i64::try_from(file.bytes)?))
}

pub(super) fn seal_digest(seal: &Seal) -> Result<String> {
    Ok(hex::encode(Sha256::digest(serde_json::to_vec(seal)?)))
}
