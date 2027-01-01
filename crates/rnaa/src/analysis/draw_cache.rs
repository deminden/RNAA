//! Bootstrap summaries that several projects share, so that a run is drawn once.
//!
//! An entry is the summary and a description beside it, which names all that the samples
//! follow from and the checksum of the summary. The description is written last, and an
//! entry without a matching one does not count. Two commands that draw the same run at the
//! same time write the same bytes, so they need no lock.
use anyhow::{Context, Result};
use rnaa_runtime::metrics::{Counter, inc};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig,
    util::{publish_file, sha256_hex},
};
use serde::{Deserialize, Serialize};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

/// All that the samples of a run follow from.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Origin {
    /// Changes with the method or the form of the summary.
    pub method: u32,
    /// The first release with these samples, and not the one that drew them.
    pub kallistors: String,
    pub run: String,
    /// The read classes, and the abundances with the effective lengths.
    pub classes_sha256: String,
    pub abundance_sha256: String,
    pub samples: u32,
    pub seed: u64,
}

#[derive(Serialize, Deserialize)]
struct Description {
    origin: Origin,
    sha256: String,
    bytes: u64,
}

pub(crate) struct DrawCache {
    directory: PathBuf,
    used: AtomicUsize,
    drawn: AtomicUsize,
    refused: AtomicUsize,
}

impl Origin {
    /// The samples of a run from these files.
    pub fn of(
        run: &str,
        (classes, abundance): (&Path, &Path),
        (samples, seed): (u32, u64),
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let digest = |path: &Path| {
            ManifestArtifact::snapshot_checked("FILE", path, fence).map(|file| file.checksum)
        };
        Ok(Self {
            method: rnaa_stages::abundance::DRAWS_VERSION,
            kallistors: rnaa_storage::engines::KALLISTORS_DRAWS.into(),
            run: run.into(),
            classes_sha256: digest(classes)?,
            abundance_sha256: digest(abundance)?,
            samples,
            seed,
        })
    }
}

impl DrawCache {
    pub fn of(config: &ProjectConfig) -> Option<Self> {
        let directory = &config.storage.bootstrap_cache;
        (!directory.is_empty()).then(|| Self::at(Path::new(directory)))
    }

    pub fn at(directory: &Path) -> Self {
        Self {
            directory: directory.into(),
            used: AtomicUsize::new(0),
            drawn: AtomicUsize::new(0),
            refused: AtomicUsize::new(0),
        }
    }

    fn entry(&self, origin: &Origin) -> Result<(PathBuf, PathBuf)> {
        let key = sha256_hex(serde_json::to_vec(origin)?);
        let place = self.directory.join(&key[..2]);
        Ok((
            place.join(format!("{key}.h5")),
            place.join(format!("{key}.json")),
        ))
    }

    /// Copy the summary of these samples to `target`. False means that it must be drawn.
    pub fn take(&self, origin: &Origin, target: &Path, fence: &Fence<'_>) -> Result<bool> {
        let (summary, description) = self.entry(origin)?;
        if !description.exists() {
            self.drawn.fetch_add(1, Ordering::Relaxed);
            inc(Counter::BootstrapCacheMisses);
            return Ok(false);
        }
        let copied = check(&summary, &description, origin, fence).and_then(|()| {
            fs::create_dir_all(target.parent().context("a summary has no directory")?)?;
            publish_file(
                target,
                |staged| {
                    std::io::copy(&mut fs::File::open(&summary)?, staged)?;
                    Ok(())
                },
                fence,
            )?;
            // What was copied, not only what was there before.
            check(target, &description, origin, fence)
        });
        fence.poll()?;
        if let Err(error) = copied {
            // The new summary replaces it.
            eprintln!(
                "note: the kept bootstrap samples of {} are not used, and are drawn again: {error:#}",
                origin.run
            );
            match fs::remove_file(target) {
                Err(error) if error.kind() != std::io::ErrorKind::NotFound => {
                    return Err(error.into());
                }
                _ => {}
            }
            self.refused.fetch_add(1, Ordering::Relaxed);
            inc(Counter::BootstrapCacheRefused);
            return Ok(false);
        }
        self.used.fetch_add(1, Ordering::Relaxed);
        inc(Counter::BootstrapCacheHits);
        Ok(true)
    }

    /// Whether these samples are described here. `take` checks them.
    pub fn has(&self, origin: &Origin) -> Result<bool> {
        Ok(self.entry(origin)?.1.exists())
    }

    /// Keep a summary for others. It only saves time, so a failure does not end the analysis.
    pub fn put(&self, origin: &Origin, drawn: &Path, fence: &Fence<'_>) -> Result<()> {
        let put = || -> Result<()> {
            let (summary, description) = self.entry(origin)?;
            fs::create_dir_all(summary.parent().context("an entry has no directory")?)?;
            let file = ManifestArtifact::snapshot_checked("SUMMARY", drawn, fence)?;
            let text = serde_json::to_vec_pretty(&Description {
                origin: origin.clone(),
                sha256: file.checksum,
                bytes: file.bytes,
            })?;
            publish_file(
                &summary,
                |staged| {
                    std::io::copy(&mut fs::File::open(drawn)?, staged)?;
                    Ok(staged.as_file().sync_all()?)
                },
                fence,
            )?;
            publish_file(&description, |staged| Ok(staged.write_all(&text)?), fence)
        };
        if let Err(error) = put() {
            fence.poll()?;
            eprintln!(
                "warning: the bootstrap samples of {} are not kept in {}: {error:#}",
                origin.run,
                self.directory.display()
            );
        }
        Ok(())
    }

    pub fn report(&self) {
        let count = |counter: &AtomicUsize| counter.load(Ordering::Relaxed);
        eprintln!(
            "bootstrap cache\t{} taken\t{} new\t{} refused\t{}",
            count(&self.used),
            count(&self.drawn),
            count(&self.refused),
            self.directory.display()
        );
    }
}

fn check(summary: &Path, description: &Path, origin: &Origin, fence: &Fence<'_>) -> Result<()> {
    let known: Description = serde_json::from_slice(&fs::read(description)?)
        .with_context(|| format!("{} is damaged", description.display()))?;
    anyhow::ensure!(
        known.origin == *origin,
        "{} describes other samples",
        description.display()
    );
    let file = ManifestArtifact::snapshot_checked("SUMMARY", summary, fence)?;
    anyhow::ensure!(
        (file.bytes, &file.checksum) == (known.bytes, &known.sha256),
        "{} does not have the recorded checksum",
        summary.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_complete_entries_with_the_same_origin_are_taken() -> Result<()> {
        let root = tempfile::tempdir()?;
        let fence = Fence::never();
        let mut config = ProjectConfig::default();
        assert!(DrawCache::of(&config).is_none());
        config.storage.bootstrap_cache = root.path().join("cache").display().to_string();
        let cache = DrawCache::of(&config).expect("a cache");
        let origin = Origin {
            method: 1,
            kallistors: "0.11.0".into(),
            run: "RUN1".into(),
            classes_sha256: "a".into(),
            abundance_sha256: "b".into(),
            samples: 48,
            seed: 42,
        };
        let [drawn, target] = ["drawn", "target"].map(|name| root.path().join(name));
        fs::write(&drawn, "the summary")?;
        assert!(!cache.take(&origin, &target, &fence)?);
        cache.put(&origin, &drawn, &fence)?;
        assert!(cache.take(&origin, &target, &fence)?);
        assert_eq!(fs::read(&target)?, fs::read(&drawn)?);

        // Anything else that the samples follow from makes another entry.
        type Change = fn(&mut Origin);
        let changes: [Change; 7] = [
            |origin| origin.method += 1,
            |origin| origin.kallistors = "0.12.0".into(),
            |origin| origin.run = "RUN2".into(),
            |origin| origin.classes_sha256 = "c".into(),
            |origin| origin.abundance_sha256 = "c".into(),
            |origin| origin.samples = 100,
            |origin| origin.seed = 43,
        ];
        for change in changes {
            let mut other = origin.clone();
            change(&mut other);
            assert!(!cache.take(&other, &target, &fence)?, "{other:?}");
        }

        // A damaged summary, a summary that is cut off, and a description of something else.
        let (summary, description) = cache.entry(&origin)?;
        let good = fs::read(&description)?;
        for damage in [
            (&summary, &b"the summarx"[..]),
            (&summary, b"the"),
            (&description, b"{"),
        ] {
            fs::remove_file(damage.0)?;
            fs::write(damage.0, damage.1)?;
            assert!(!cache.take(&origin, &target, &fence)?);
            assert!(!target.exists());
            cache.put(&origin, &drawn, &fence)?;
            assert!(cache.take(&origin, &target, &fence)?);
            assert_eq!(fs::read(&description)?, good);
        }
        // An interrupted command leaves no description.
        fs::remove_file(&description)?;
        assert!(!cache.take(&origin, &target, &fence)?);
        Ok(())
    }
}
