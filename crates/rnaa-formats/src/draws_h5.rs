//! Every bootstrap sample of a run in one table, `draws` by `transcripts`.
//!
//! Most transcripts of a run have no reads in any sample, so only the others have a
//! column. Counts are 32-bit numbers, which is far more exact than a sample is.
use crate::{hdf_output, hdf_source};
use anyhow::{Context, Result, bail};
use hdf5_pure::{DeflateLevel, FileBuilder};
use rnaa_runtime::Fence;
use std::{
    fs::{File, Metadata},
    io::Write,
};

/// Counts in one compressed part, which has to fit into one bounded read.
const CHUNK: u64 = 128 * 1024;

/// Samples by transcript, with the transcripts in the order of the abundance file.
#[derive(Debug, PartialEq)]
pub struct Draws {
    transcripts: usize,
    /// Transcripts with a count in any sample.
    used: Vec<u32>,
    counts: Vec<Vec<f32>>,
}

impl Draws {
    pub fn of(samples: &[Vec<f64>]) -> Result<Self> {
        let transcripts = samples.first().map_or(0, Vec::len);
        if transcripts == 0 || samples.iter().any(|sample| sample.len() != transcripts) {
            bail!("bootstrap samples must have the same transcripts");
        }
        let used: Vec<u32> = (0..u32::try_from(transcripts)?)
            .filter(|&row| {
                samples
                    .iter()
                    .any(|sample| sample[row as usize] as f32 > 0.0)
            })
            .collect();
        let counts = samples
            .iter()
            .map(|sample| {
                used.iter()
                    .map(|&row| sample[row as usize] as f32)
                    .collect()
            })
            .collect();
        Ok(Self {
            transcripts,
            used,
            counts,
        })
    }

    /// All transcripts of each sample.
    pub fn samples(&self) -> Vec<Vec<f64>> {
        let sample = |counts: &Vec<f32>| {
            let mut all = vec![0.0; self.transcripts];
            for (&row, &count) in self.used.iter().zip(counts) {
                all[row as usize] = f64::from(count);
            }
            all
        };
        self.counts.iter().map(sample).collect()
    }

    pub fn write(&self, output: impl Write, fence: &Fence<'_>) -> Result<()> {
        let columns = self.used.len() as u64;
        let mut file = FileBuilder::new();
        file.create_dataset("rnaa_draws_schema").with_u32_data(&[1]);
        file.create_dataset("n_transcripts")
            .with_u32_data(&[self.transcripts.try_into()?]);
        file.create_dataset("transcripts").with_u32_data(&self.used);
        let table = file.create_dataset("draws");
        table
            .with_f32_data(&self.counts.concat())
            .with_shape(&[self.counts.len() as u64, columns]);
        if columns > 0 {
            // Bytes of the same weight are alike, and so compress better together.
            table
                .with_chunks(&[1, columns.min(CHUNK)])
                .with_shuffle()
                // A fifth smaller than with the first level, for one second.
                .with_deflate(DeflateLevel::Two);
        }
        hdf_output::finish(file, output, None, fence)
    }

    /// Read a file whose identity the caller has verified.
    pub fn read(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        let (file, source) =
            hdf_source::open(file, observed, hdf_source::ReadMode::Contiguous, fence)?;
        let bytes = hdf5_pure::Source::len(&source);
        if hdf_source::scalar(&file, "rnaa_draws_schema", bytes)? != 1 {
            bail!("unsupported format of bootstrap samples");
        }
        let transcripts = hdf_source::scalar(&file, "n_transcripts", bytes)?;
        let column =
            hdf_source::dataset(&file, "transcripts", hdf_source::integer(4), None, bytes)?;
        let mut used = Vec::new();
        for start in (0..column.len).step_by(CHUNK as usize) {
            let rows = CHUNK.min(column.len - start);
            used.extend(source.decode(column.data.read_u32_rows(start, rows))?);
        }
        let table = file.dataset("draws").context("no bootstrap samples")?;
        let shape = table.shape()?;
        let &[draws, columns] = shape.as_slice() else {
            bail!("bootstrap samples must be a table");
        };
        let sorted = used.windows(2).all(|pair| pair[0] < pair[1]);
        if columns != used.len() as u64
            || draws > 1_000_000
            || !sorted
            || used.last().is_some_and(|last| *last >= transcripts)
        {
            bail!("the table of bootstrap samples does not fit its transcripts");
        }
        let mut counts = Vec::new();
        for draw in 0..draws {
            fence.poll()?;
            let row = match columns {
                0 => Vec::new(),
                _ => source.decode(table.read_f32_rows(draw, 1))?,
            };
            if row.iter().any(|count| !count.is_finite() || *count < 0.0) {
                bail!("invalid count in a bootstrap sample");
            }
            counts.push(row);
        }
        source.finish_read(fence)?;
        Ok(Self {
            transcripts: transcripts.try_into()?,
            used,
            counts,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_come_back_as_32_bit_numbers_without_the_unused_transcripts() -> Result<()> {
        let samples = vec![
            vec![0.0, 1.5, 0.0, 1.0 / 3.0, 0.0],
            vec![0.0, 0.0, 0.0, 7.0, 0.0],
            vec![0.0, 2e9, 0.0, 0.0, 1e-60],
        ];
        let draws = Draws::of(&samples)?;
        assert_eq!(draws.used, [1, 3]);
        let root = tempfile::tempdir()?;
        let path = root.path().join("draws.h5");
        draws.write(File::create(&path)?, &Fence::never())?;
        let read = |path| Draws::read(File::open(path)?, None, &Fence::never());
        assert_eq!(read(&path)?, draws);
        for (got, wanted) in draws
            .samples()
            .iter()
            .flatten()
            .zip(samples.iter().flatten())
        {
            assert!(
                (got - wanted).abs() <= 1e-7 * wanted.max(1e-30),
                "{got} {wanted}"
            );
        }

        // Real runs have more transcripts than one part holds.
        let many: Vec<_> = (0..400_000_u32).map(|n| f64::from(n) / 7.0).collect();
        let many = Draws::of(&[many.clone(), many.into_iter().rev().collect()])?;
        many.write(File::create(&path)?, &Fence::never())?;
        assert_eq!(read(&path)?, many);

        let nothing = Draws::of(&[vec![0.0; 3], vec![0.0; 3]])?;
        nothing.write(File::create(&path)?, &Fence::never())?;
        assert_eq!(read(&path)?.samples(), vec![vec![0.0; 3]; 2]);
        assert!(Draws::of(&[vec![1.0], vec![]]).is_err());
        Ok(())
    }
}
