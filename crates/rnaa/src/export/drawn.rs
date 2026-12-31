//! A counted run with bootstrap samples drawn from its read classes.
use crate::analysis::isoforms;
use anyhow::{Context, Result};
use rnaa_ingest::quant::{Kallisto, classes::RunClasses};
use rnaa_storage::{Fence, ManifestArtifact, QuantArtifacts};
use serde_json::Value;
use std::{fs, path::Path};

pub(super) struct Drawn {
    names: Vec<String>,
    lengths: Vec<u32>,
    counts: Vec<f64>,
    effective_lengths: Vec<f64>,
    /// The content of `run_info.json`.
    info: Value,
    fragment_lengths: Option<Vec<u32>>,
    processed: u64,
    pub samples: Vec<Vec<f64>>,
}

impl Drawn {
    /// `seed` is that of the run, or nothing for the one that its classes were kept with.
    pub fn new(
        run: &QuantArtifacts,
        samples: u32,
        seed: Option<u64>,
        threads: usize,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let info: Value = serde_json::from_slice(&fs::read(&run.run_info_json)?)?;
        let abundance =
            ManifestArtifact::snapshot_checked("ABUNDANCE.H5", &run.abundance_h5, fence)?;
        let mut counts = Vec::new();
        rnaa_stages::abundance::visit(&abundance, fence, |row| {
            counts.push(row.est_counts);
            Ok(())
        })?;
        let (transcripts, effective_lengths) = isoforms::transcripts(&abundance, &info, fence)?;
        let (names, lengths) = (transcripts.names.clone(), transcripts.lengths.clone());
        let classes = RunClasses::read(&run.classes, &run.run_accession, transcripts)?;
        let seed = seed.or(classes.seed).context("the classes name no seed")?;
        Ok(Self {
            samples: classes.draw((samples, seed), &effective_lengths, threads)?,
            fragment_lengths: serde_json::from_value(
                info["rnaa_quant"]["fragment_length_hist"].clone(),
            )?,
            processed: info["n_processed"].as_u64().unwrap_or_default(),
            names,
            lengths,
            counts,
            effective_lengths,
            info,
        })
    }

    /// Add the reads of another run of the same sample. A sum of independent samples is a
    /// sample of the sum, so the first ones of all runs belong together, and so on.
    pub fn pool(&mut self, other: Self) -> Result<()> {
        anyhow::ensure!(
            self.names == other.names && self.lengths == other.lengths,
            "the runs were counted with different references"
        );
        // As for tests of genes: the length that gives the same total abundance.
        let lengths = self
            .effective_lengths
            .iter_mut()
            .zip(&other.effective_lengths);
        for ((length, more), (count, added)) in lengths.zip(self.counts.iter().zip(&other.counts)) {
            let total = count + added;
            *length = if total > 0.0 {
                total / (count / *length + added / more)
            } else {
                (*length + more) / 2.0
            };
        }
        let add = |sum: &mut [f64], more: &[f64]| {
            for (sum, more) in sum.iter_mut().zip(more) {
                *sum += more;
            }
        };
        add(&mut self.counts, &other.counts);
        for (sum, more) in self.samples.iter_mut().zip(&other.samples) {
            add(sum, more);
        }
        self.processed += other.processed;
        // There is no such table for single-end reads.
        self.fragment_lengths = match (self.fragment_lengths.take(), other.fragment_lengths) {
            (Some(mut sum), Some(more)) if sum.len() == more.len() => {
                for (sum, more) in sum.iter_mut().zip(more) {
                    *sum = sum.saturating_add(more);
                }
                Some(sum)
            }
            _ => None,
        };
        Ok(())
    }

    /// The transcripts in the order of the rows, with their lengths.
    pub fn transcripts_sha256(&self) -> String {
        let rows = self.names.iter().zip(&self.lengths);
        let text: String = rows
            .map(|(name, length)| format!("{name}\t{length}\n"))
            .collect();
        rnaa_storage::util::sha256_hex(text)
    }

    /// Say in the file itself what it holds, where kallisto writes its command.
    pub fn describe(&mut self, text: String) {
        self.info["call"] = text.into();
    }

    /// Hand everything but the samples to a writer of kallisto's format.
    pub fn with_table<T>(&self, write: impl FnOnce(Kallisto<'_>) -> Result<T>) -> Result<T> {
        let text = |name: &str| self.info[name].as_str().unwrap_or_default();
        let names: Vec<_> = self.names.iter().map(String::as_str).collect();
        write(Kallisto {
            names: &names,
            lengths: &self.lengths,
            counts: &self.counts,
            effective_lengths: &self.effective_lengths,
            processed: self.processed,
            fragment_lengths: self.fragment_lengths.as_deref(),
            index_version: self.info["index_version"].as_u64().unwrap_or_default(),
            version: text("kallisto_version"),
            call: text("call"),
            start_time: text("start_time"),
        })
    }
}

/// A complete file appears under its name, with the permissions that others would have.
pub(super) fn publish(target: &Path, write: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    let parent = target.parent().context("a file has no directory")?;
    let staged = tempfile::Builder::new()
        .prefix(&staged_prefix(target))
        .permissions(like_others())
        .tempfile_in(parent)?;
    write(staged.path())?;
    staged.persist(target)?;
    Ok(())
}

/// How the names of its incomplete files begin, for those who end such a program.
pub(crate) fn staged_prefix(target: &Path) -> String {
    let name = target.file_name().unwrap_or_default().to_string_lossy();
    format!(".rnaa-{name}-")
}

/// The umask of the user still applies.
pub(super) fn like_others() -> fs::Permissions {
    use std::os::unix::fs::PermissionsExt;
    fs::Permissions::from_mode(0o666)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(counts: [f64; 3], lengths: [f64; 3], samples: Vec<Vec<f64>>) -> Drawn {
        Drawn {
            names: ["a", "b", "c"].map(String::from).to_vec(),
            lengths: vec![100; 3],
            counts: counts.to_vec(),
            effective_lengths: lengths.to_vec(),
            info: Value::Null,
            fragment_lengths: None,
            processed: 10,
            samples,
        }
    }

    #[test]
    fn pooled_runs_add_up_and_keep_the_total_abundance() -> Result<()> {
        let mut first = run(
            [10.0, 0.0, 0.0],
            [50.0, 40.0, 30.0],
            vec![vec![9.0, 1.0, 0.0], vec![10.0, 0.0, 0.0]],
        );
        let second = run(
            [30.0, 5.0, 0.0],
            [100.0, 80.0, 50.0],
            vec![vec![31.0, 4.0, 0.0], vec![29.0, 6.0, 0.0]],
        );
        first.pool(second)?;
        assert_eq!(first.counts, [40.0, 5.0, 0.0]);
        assert_eq!(first.effective_lengths, [40.0 / 0.5, 80.0, 40.0]);
        assert_eq!(first.samples, [[40.0, 5.0, 0.0], [39.0, 6.0, 0.0]]);
        assert_eq!(first.processed, 20);
        let mut other = run([0.0; 3], [1.0; 3], Vec::new());
        other.names[0] = "other".into();
        assert!(first.pool(other).is_err());
        Ok(())
    }
}
