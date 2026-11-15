//! Global ownership follows the same verified count-backed input purge receipt.
use super::*;

impl Database {
    pub(in crate::generations) fn file_trash_view_absence(
        &self,
        producer: &Seal,
        file: &ManifestArtifact,
    ) -> Result<Option<&'static str>> {
        if !matches!(
            producer.head.output_group,
            OutputGroup::Download | OutputGroup::Extract | OutputGroup::Preprocess
        ) {
            return Ok(None);
        }
        for row in self.file_trash_rows_filtered(None, Some(&file.path))? {
            if row.state != "RESTORED"
                && row.descriptor.producer.as_deref() == Some(&producer.head.generation_id)
                && row.descriptor.source.path == file.path
                && row.descriptor.source.checksum_type == file.checksum_type
                && row.descriptor.source.checksum == file.checksum
                && row.descriptor.source.bytes == file.bytes
            {
                return Ok(Some(match row.state.as_str() {
                    "PURGED" => {
                        "input file was permanently purged; view migration cannot restore it"
                    }
                    "PURGING" => "finish pending input purge; view migration cannot restore it",
                    "RESTORING" => "finish pending input restore before migrating views",
                    "MOVING" => "finish input trash and restore it before migrating views",
                    "TRASHED" => "restore retained input file trash before migrating views",
                    _ => bail!("unknown input retention state; preserve its bytes"),
                }));
            }
        }
        Ok(None)
    }

    /// The caller retains an existing read-only SQL snapshot and immediate
    /// project pin. A missing or damaged receipt never grants absence authority.
    pub(crate) fn shared_input_file_purged(
        &self,
        generation: &str,
        path: &str,
        sha256: &str,
        bytes: u64,
        shared_path: &Path,
    ) -> Result<bool> {
        let db = self.with_inspection_limits(crate::generations::GenerationInspectionLimits {
            max_json_bytes: 16 * 1024 * 1024,
            max_catalog_rows: 4096,
            max_tree_entries: 4096,
            max_tree_depth: 64,
            config_file_bytes: None,
        })?;
        let producer = db
            .committed_seal(generation)?
            .context("shared input producer disappeared")?;
        if !matches!(
            producer.head.output_group,
            OutputGroup::Download | OutputGroup::Extract | OutputGroup::Preprocess
        ) {
            return Ok(false);
        }
        let rows = db.file_trash_rows_filtered(None, Some(path))?;
        let matching = rows
            .iter()
            .filter(|row| {
                row.state == "PURGED"
                    && row.descriptor.producer.as_deref() == Some(generation)
                    && row.descriptor.canonical_source == path
            })
            .collect::<Vec<_>>();
        if matching.is_empty() {
            return Ok(false);
        }
        if matching.len() != 1 {
            bail!("ambiguous shared input purge receipts; retain ownership");
        }
        let descriptor = &matching[0].descriptor;
        // file_trash_rows_filtered already checks canonical JSON, independent
        // receipt bytes, count consumer/binding, producer seal and lineage.
        if descriptor.source.checksum_type != "sha256"
            || descriptor.record.checksum_type != "sha256"
            || descriptor.record.checksum != sha256
            || descriptor.source.path != path
            || descriptor.record.path != path
            || descriptor.source.checksum != sha256
            || descriptor.source.bytes != bytes
            || descriptor.record.blob_id.as_deref() != Some(format!("sha256:{sha256}").as_str())
            || descriptor.record.shared_path.as_deref().map(Path::new) != Some(shared_path)
        {
            bail!("shared input purge differs from its original blob authority");
        }
        for absent in [
            db.original_file_path(descriptor, false)?,
            db.file_trash_path(&descriptor.trash_id, false)?,
        ] {
            match absent.symlink_metadata() {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => return Err(e.into()),
                Ok(_) => bail!("purged shared input still has local data; retain ownership"),
            }
        }
        let active: bool = db.read(|conn| {
            Ok(conn.query_row(
                "SELECT EXISTS(SELECT 1 FROM artifacts WHERE project_id=?1 AND path=?2)",
                params![self.project_id(), path],
                |row| row.get(0),
            )?)
        })?;
        if active {
            bail!("purged shared input has an active registration; retain ownership");
        }
        Ok(true)
    }
}
