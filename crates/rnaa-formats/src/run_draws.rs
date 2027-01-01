//! Effective lengths, counts and bootstrap samples of each run of one biological sample.
//!
//! Sums of runs lose what isoform shares need: a transcript has another effective length
//! in each run, so that its abundance in a sample is a sum of ratios.
use anyhow::{Context, Result, ensure};
use hdf5_pure::{DeflateLevel, FileAccessProperties, FileBuilder, FileLocking};
use std::path::Path;

/// Rows that are compressed together.
const ROWS: u64 = 1024;
/// Largest relative error of a sum of 32-bit numbers beside that of 64-bit numbers.
const ROUNDING: f64 = 1e-6;

struct Run {
    name: String,
    effective_lengths: Vec<f64>,
    counts: Vec<f64>,
    /// Transcripts with a value in any sample, and these values by transcript.
    rows: Vec<usize>,
    values: Vec<f32>,
}

/// The runs in the order in which they are added.
pub struct RunDraws {
    samples: usize,
    runs: Vec<Run>,
}

impl RunDraws {
    pub fn new(samples: usize) -> Self {
        Self {
            samples,
            runs: Vec::new(),
        }
    }

    pub fn add(
        &mut self,
        name: &str,
        effective_lengths: &[f64],
        counts: &[f64],
        samples: &[Vec<f64>],
    ) {
        let of = |row: usize| samples.iter().map(move |sample| sample[row]);
        let rows: Vec<_> = (0..counts.len())
            .filter(|&row| of(row).any(|value| value != 0.0))
            .collect();
        self.runs.push(Run {
            name: name.into(),
            effective_lengths: effective_lengths.into(),
            counts: counts.into(),
            values: rows
                .iter()
                .flat_map(|&row| of(row).map(|value| value as f32))
                .collect(),
            rows,
        });
    }

    /// Write a file that `check` reads.
    pub fn write(self, path: &Path, transcripts_sha256: &str) -> Result<()> {
        let transcripts = self.runs.first().context("no runs")?.counts.len();
        let mut used = vec![false; transcripts];
        for run in &self.runs {
            run.rows.iter().for_each(|&row| used[row] = true);
        }
        let rows: Vec<_> = (0..transcripts).filter(|&row| used[row]).collect();
        let (runs, samples) = (self.runs.len() as u64, self.samples as u64);
        let mut draws = vec![0_f32; self.runs.len() * rows.len() * self.samples];
        let mut place = vec![0; transcripts];
        for (number, &row) in rows.iter().enumerate() {
            place[row] = number;
        }
        for (run, target) in self
            .runs
            .iter()
            .zip(draws.chunks_mut((rows.len() * self.samples).max(1)))
        {
            for (&row, values) in run.rows.iter().zip(run.values.chunks(self.samples)) {
                target[place[row] * self.samples..][..self.samples].copy_from_slice(values);
            }
        }
        let mut file = FileBuilder::new();
        let names: Vec<_> = self.runs.iter().map(|run| run.name.as_str()).collect();
        file.create_dataset("runs").with_strings(&names)?;
        file.create_dataset("transcripts_sha256")
            .with_strings(&[transcripts_sha256])?;
        let table = |of: fn(&Run) -> &[f64]| self.runs.iter().flat_map(of).copied().collect();
        let tables: [(_, Vec<_>); 2] = [
            ("eff_lengths", table(|run| &run.effective_lengths)),
            ("est_counts", table(|run| &run.counts)),
        ];
        for (name, values) in tables {
            file.create_dataset(name)
                .with_data::<f64>(&values)
                .with_shape(&[runs, transcripts as u64])
                .with_chunks(&[1, transcripts as u64])
                .with_shuffle()
                .with_deflate(DeflateLevel::One);
        }
        let numbers: Vec<_> = rows.iter().map(|&row| row as i32).collect();
        file.create_dataset("transcripts")
            .with_data::<i32>(&numbers);
        if !rows.is_empty() {
            file.create_dataset("draws")
                .with_data::<f32>(&draws)
                .with_shape(&[runs, rows.len() as u64, samples])
                .with_chunks(&[1, ROWS.min(rows.len() as u64), samples])
                .with_shuffle()
                .with_deflate(DeflateLevel::One);
        }
        file.write(path)?;
        Ok(())
    }
}

/// The sums of a biological sample over its runs.
pub struct Sums<'a> {
    pub counts: &'a [f64],
    pub effective_lengths: &'a [f64],
    pub samples: &'a [Vec<f64>],
}

/// Whether the values of the runs in the file at `path` give the abundances and samples
/// of the biological sample.
pub fn check(path: &Path, sums: &Sums<'_>) -> Result<()> {
    // Shared storage does not support locks reliably, and nobody else writes this file.
    let unlocked = FileAccessProperties::new().with_locking(FileLocking::Disabled);
    let file = hdf5_pure::File::open_with_options(path, unlocked)?;
    let transcripts = sums.counts.len();
    let counts = file.dataset("est_counts")?.read::<f64>()?;
    let lengths = file.dataset("eff_lengths")?.read::<f64>()?;
    ensure!(
        counts.len() == lengths.len() && counts.len().is_multiple_of(transcripts.max(1)),
        "a table of the runs has another size"
    );
    let of = |values: &[f64], row: usize| -> Vec<f64> {
        let values = values.iter().skip(row).step_by(transcripts);
        values.copied().collect()
    };
    let (mut masses, mut wanted) = (Vec::new(), Vec::new());
    for (row, (&count, &length)) in sums.counts.iter().zip(sums.effective_lengths).enumerate() {
        let own = of(&counts, row);
        ensure!(
            own.iter().sum::<f64>() == count,
            "counts of transcript {row}"
        );
        let ratios = own
            .iter()
            .zip(of(&lengths, row))
            .map(|(count, length)| count / length);
        masses.push(ratios.sum::<f64>());
        wanted.push(count / length);
    }
    let [all, all_wanted] = [&masses, &wanted].map(|masses| masses.iter().sum::<f64>());
    for (row, (mass, wanted)) in masses.iter().zip(&wanted).enumerate() {
        let [tpm, wanted] = [mass / all, wanted / all_wanted].map(|share| share * 1e6);
        ensure!(
            all == 0.0 || (tpm - wanted).abs() <= 1e-9 * wanted,
            "TPM of transcript {row}: {tpm} instead of {wanted}"
        );
    }
    let rows = file.dataset("transcripts")?.read::<i32>()?;
    let draws = match rows.is_empty() {
        true => Vec::new(),
        false => file.dataset("draws")?.read::<f32>()?,
    };
    let each = rows.len() * sums.samples.len();
    let mut rows = rows.into_iter().enumerate().peekable();
    for row in 0..transcripts {
        let place = rows.next_if(|(_, next)| *next as usize == row);
        for (number, sample) in sums.samples.iter().enumerate() {
            let sum: f64 = place.map_or(0.0, |(place, _)| {
                let first = place * sums.samples.len() + number;
                let values = draws.iter().skip(first).step_by(each);
                values.map(|&value| f64::from(value)).sum()
            });
            ensure!(
                (sum - sample[row]).abs() <= ROUNDING * sample[row],
                "sample {number} of transcript {row}: {sum} instead of {}",
                sample[row]
            );
        }
    }
    ensure!(rows.next().is_none(), "the transcripts are not in order");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_are_checked_against_their_sums() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("runs.h5");
        let mut runs = RunDraws::new(2);
        let draws = [
            [vec![9.5, 0.0, 0.0], vec![10.1, 0.0, 0.0]],
            [vec![31.3, 0.0, 4.0], vec![29.0, 0.0, 6.0]],
        ];
        runs.add("RUN1", &[50.0, 40.0, 30.0], &[10.0, 0.0, 0.0], &draws[0]);
        runs.add("RUN2", &[100.0, 80.0, 50.0], &[30.0, 0.0, 5.0], &draws[1]);
        runs.write(&path, "digest")?;
        let file = hdf5_pure::File::open(&path)?;
        assert_eq!(file.dataset("runs")?.read_string()?, ["RUN1", "RUN2"]);
        assert_eq!(file.dataset("transcripts")?.read::<i32>()?, [0, 2]);
        assert_eq!(file.dataset("draws")?.shape()?, [2, 2, 2]);
        let values = file.dataset("draws")?.read::<f32>()?;
        assert_eq!(values, [9.5, 10.1, 0.0, 0.0, 31.3, 29.0, 4.0, 6.0]);
        let counts = [40.0, 0.0, 5.0];
        let effective_lengths = [80.0, 60.0, 50.0];
        let samples = [vec![40.8, 0.0, 4.0], vec![39.1, 0.0, 6.0]];
        let verdict = |counts: &[f64], effective_lengths: &[f64], samples: &[Vec<f64>]| {
            let sums = Sums {
                counts,
                effective_lengths,
                samples,
            };
            check(&path, &sums).map_err(|error| error.to_string())
        };
        verdict(&counts, &effective_lengths, &samples).unwrap();
        let wrong = |result: Result<(), String>, text: &str| {
            let error = result.unwrap_err();
            assert!(error.starts_with(text), "{error}");
        };
        wrong(
            verdict(&[40.0, 0.0, 6.0], &effective_lengths, &samples),
            "counts",
        );
        wrong(verdict(&counts, &[90.0, 60.0, 50.0], &samples), "TPM");
        let mut other = samples.clone();
        other[1][1] = 0.5;
        wrong(
            verdict(&counts, &effective_lengths, &other),
            "sample 1 of transcript 1",
        );
        Ok(())
    }
}
