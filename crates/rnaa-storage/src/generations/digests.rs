//! Reuse qualified process digests for sealed generation files across commands.
use super::*;
use crate::manifest::digest_cache::{self, Algorithm, FileIdentity};

impl Database {
    /// Seed the process cache for this precise sealed witness. Normal payload
    /// verification still checks the named file and its recorded digest. Return
    /// true if a subsequent successful check may supply a missing cache entry.
    pub(super) fn restore_sealed_digest(
        &self,
        head: &GenerationHead,
        witness: &ManifestArtifact,
    ) -> bool {
        let path = Path::new(&witness.path);
        if !digest_cache::enabled() || !path.starts_with(&head.payload_path) {
            return false;
        }
        let Ok(metadata) = path.symlink_metadata() else {
            return false;
        };
        if !metadata.is_file()
            || !metadata.permissions().readonly()
            || metadata.len() != witness.bytes
            || digest_cache::lookup(path, Algorithm::Sha256, &metadata).is_some()
        {
            return false;
        }
        let Some(identity) =
            digest_cache::reusable_identity(path, &metadata, digest_cache::DigestStart::now())
        else {
            return true;
        };
        let Ok(key) = fs::canonicalize(path) else {
            return false;
        };
        let saved = self.read(|connection| {
            Ok(connection.prepare_cached(
                "SELECT identity FROM reference_index_digests WHERE path=?1 AND generation_id=?2 AND sha256=?3",
            )?.query_row(
                params![key.to_str(), head.generation_id, witness.checksum],
                |row| row.get::<_, String>(0),
            ).optional()?)
        });
        if let Ok(Some(saved)) = saved
            && serde_json::from_str::<FileIdentity>(&saved).ok() == Some(identity)
        {
            digest_cache::remember(path, Algorithm::Sha256, identity, &witness.checksum);
            return false;
        }
        true
    }

    /// Save digests already authenticated for unchanged, read-only files
    /// after publication. Cache writes can only name matching sealed inventory.
    pub fn cache_sealed_digests<'a>(
        &self,
        head: &GenerationHead,
        files: impl IntoIterator<Item = &'a ManifestArtifact>,
    ) {
        if self.read_only || self.has_atomic_session() || !digest_cache::enabled() {
            return;
        }
        let entries: Vec<_> = files
            .into_iter()
            .filter_map(|witness| {
                let path = Path::new(&witness.path);
                let metadata = path.symlink_metadata().ok()?;
                if !path.starts_with(&head.payload_path)
                    || !metadata.is_file()
                    || !metadata.permissions().readonly()
                    || metadata.len() != witness.bytes
                    || digest_cache::lookup(path, Algorithm::Sha256, &metadata).as_deref()
                        != Some(witness.checksum.as_str())
                {
                    return None;
                }
                let identity = serde_json::to_string(&FileIdentity::of(&metadata)?).ok()?;
                Some((witness, fs::canonicalize(path).ok()?, identity))
            })
            .collect();
        if entries.is_empty() {
            return;
        }
        // The originating job can already be complete. The committed inventory
        // authorizes the cache update independently of that job lease.
        let mut cache = self.clone();
        cache.job = None;
        if let Err(error) = cache.write(|connection| {
            let mut insert = connection.prepare_cached(
                "INSERT INTO reference_index_digests(path,generation_id,identity,sha256)
                 SELECT ?1, f.generation_id, ?2, f.sha256
                 FROM generation_files f JOIN artifact_generations g USING (generation_id)
                 WHERE g.state='COMMITTED' AND g.project_id=?3 AND f.generation_id=?4
                 AND f.path=?5 AND f.sha256=?6 AND f.bytes=?7
                 ON CONFLICT(path) DO UPDATE SET generation_id=excluded.generation_id,
                    identity=excluded.identity,sha256=excluded.sha256
                 WHERE generation_id!=excluded.generation_id
                    OR identity!=excluded.identity OR sha256!=excluded.sha256",
            )?;
            for (file, key, identity) in entries {
                if let Some(key) = key.to_str() {
                    insert.execute(params![
                        key,
                        identity,
                        cache.project_id(),
                        head.generation_id,
                        file.path,
                        file.checksum,
                        i64::try_from(file.bytes)?,
                    ])?;
                }
            }
            Ok(())
        }) {
            tracing::debug!(%error, "sealed file digests could not be cached");
        }
    }
}
