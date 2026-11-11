//! Scoped limits for catalog JSON and payload verification during inspection.
use crate::Database;
use anyhow::{Context, Result, bail};
use rusqlite::Row;
use std::{fs::File, io::Read, path::Path};

#[derive(Debug, Clone, Copy)]
pub struct GenerationInspectionLimits {
    pub max_json_bytes: u64,
    pub max_tree_entries: u64,
    pub max_tree_depth: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct GenerationMetadataPlan {
    pub limits: GenerationInspectionLimits,
    pub memory_bytes: u64,
}
impl Database {
    /// Inspect only lengths in SQLite, before copying or decoding JSON values.
    /// Both project analysis heads are included because strict correlation export
    /// can also require the selected DE request.
    pub fn analysis_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        let encoded: i64 = self.read(|connection| {
            Ok(connection.query_row("SELECT COALESCE(SUM(
                length(CAST(COALESCE(g.inventory_json,'') AS BLOB)) +
                length(CAST(COALESCE(g.artifacts_json,'') AS BLOB)) +
                length(CAST(COALESCE(r.request_json,'') AS BLOB))),0)
                FROM generation_heads h JOIN artifact_generations g ON g.generation_id=h.generation_id
                LEFT JOIN scientific_requests r ON r.project_id=h.project_id AND r.request_sha256=g.request_sha256
                WHERE h.project_id=?1 AND h.subject=?1 AND h.output_group IN ('de','corr')",
                [self.project_id()], |row| row.get(0))?)
        })?;
        let encoded = u64::try_from(encoded).context("invalid generation metadata size")?;
        // Pretty seal witnesses can be larger than compact catalog JSON. Keep
        // room for that representation and decoded structures, not just bytes.
        let json = encoded
            .checked_mul(4)
            .and_then(|n| n.checked_add(4096))
            .context("generation inspection JSON estimate overflow")?;
        let memory = json
            .checked_mul(32)
            .and_then(|n| n.checked_add(64 * 1024 * 1024))
            .context("generation inspection memory estimate overflow")?;
        Ok(GenerationMetadataPlan {
            limits: GenerationInspectionLimits {
                max_json_bytes: json,
                max_tree_entries: (json / 32).max(4096),
                max_tree_depth: 64,
            },
            memory_bytes: memory,
        })
    }

    /// Preserve ownership/transaction fences on a clone while limiting its reads.
    pub fn with_inspection_limits(&self, limits: GenerationInspectionLimits) -> Result<Self> {
        if limits.max_json_bytes == 0
            || limits.max_tree_entries == 0
            || limits.max_tree_depth == 0
            || limits.max_tree_depth > 1024
            || limits.max_json_bytes == u64::MAX
        {
            bail!("invalid generation inspection limits");
        }
        let mut bounded = self.clone();
        bounded.inspection_limits = Some(limits);
        Ok(bounded)
    }

    pub(crate) fn inspection_text(&self, row: &Row<'_>, index: usize) -> rusqlite::Result<String> {
        let text = row.get_ref(index)?.as_str().map_err(|error| {
            rusqlite::Error::FromSqlConversionFailure(
                index,
                rusqlite::types::Type::Text,
                Box::new(error),
            )
        })?;
        if self
            .inspection_limits
            .is_some_and(|limits| text.len() as u64 > limits.max_json_bytes)
        {
            return Err(rusqlite::Error::FromSqlConversionFailure(
                index,
                rusqlite::types::Type::Text,
                std::io::Error::other("catalog JSON exceeds its admitted inspection byte limit")
                    .into(),
            ));
        }
        Ok(text.to_owned())
    }

    pub(crate) fn inspection_optional_text(
        &self,
        row: &Row<'_>,
        index: usize,
    ) -> rusqlite::Result<Option<String>> {
        if matches!(row.get_ref(index)?, rusqlite::types::ValueRef::Null) {
            Ok(None)
        } else {
            self.inspection_text(row, index).map(Some)
        }
    }

    pub(super) fn read_seal_witness(&self, path: &Path) -> Result<Vec<u8>> {
        let Some(limits) = self.inspection_limits else {
            return Ok(std::fs::read(path)?);
        };
        let file = File::open(path)?;
        if file.metadata()?.len() > limits.max_json_bytes {
            bail!("seal witness exceeds its admitted inspection byte limit");
        }
        let mut input = file.take(limits.max_json_bytes + 1);
        let mut bytes = Vec::new();
        let mut buffer = [0; 64 * 1024];
        loop {
            self.check_job()?;
            let count = input.read(&mut buffer)?;
            if count == 0 {
                break;
            }
            if bytes.len() as u64 + count as u64 > limits.max_json_bytes {
                bail!("seal witness grew past its admitted inspection byte limit");
            }
            bytes.extend_from_slice(&buffer[..count]);
        }
        Ok(bytes)
    }
}
