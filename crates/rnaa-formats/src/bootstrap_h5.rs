//! Spread of the bootstrap samples of one run, a value per transcript in the
//! row order of its abundance file.
use crate::{
    hdf_output,
    hdf_source::{self as source, ReadMode, dataset, float, integer, scalar},
};
use anyhow::{Result, bail};
use hdf5_pure::{DeflateLevel, FileBuilder, Source};
use rnaa_runtime::Fence;
use std::{
    fs::{File, Metadata},
    io::Write,
};

const WINDOW: u64 = 64 * 1024;
const CHUNK: u64 = 4 * WINDOW;

/// Mean and standard deviation of each transcript's estimated count.
#[derive(Debug, Clone, PartialEq)]
pub struct BootstrapSummary {
    pub samples: u32,
    pub mean: Vec<f64>,
    pub sd: Vec<f64>,
}

impl BootstrapSummary {
    /// Summarize samples of equal length.
    pub fn of(samples: &[Vec<f64>]) -> Result<Self> {
        let transcripts = samples.first().map_or(0, Vec::len);
        if samples.len() < 2 || samples.iter().any(|sample| sample.len() != transcripts) {
            bail!("a bootstrap summary needs at least two samples of equal length");
        }
        let count = samples.len() as f64;
        let mut mean = vec![0.0; transcripts];
        let mut sd = vec![0.0; transcripts];
        for sample in samples {
            for (mean, value) in mean.iter_mut().zip(sample) {
                *mean += value / count;
            }
        }
        for sample in samples {
            for ((square, value), mean) in sd.iter_mut().zip(sample).zip(&mean) {
                *square += (value - mean).powi(2);
            }
        }
        for square in &mut sd {
            *square = (*square / (count - 1.0)).sqrt();
        }
        Ok(Self {
            samples: samples.len().try_into()?,
            mean,
            sd,
        })
    }

    fn validate(&self) -> Result<()> {
        let valid = |value: &f64| value.is_finite() && *value >= 0.0;
        if self.samples < 2
            || self.mean.is_empty()
            || self.mean.len() != self.sd.len()
            || !self.mean.iter().chain(&self.sd).all(valid)
        {
            bail!("invalid bootstrap summary");
        }
        Ok(())
    }

    pub fn write(&self, output: impl Write, fence: &Fence<'_>) -> Result<()> {
        self.validate()?;
        let mut file = FileBuilder::new();
        file.create_dataset("rnaa_bootstrap_schema")
            .with_u32_data(&[2]);
        file.create_dataset("samples")
            .with_u32_data(&[self.samples]);
        for (name, values) in [("mean", &self.mean), ("sd", &self.sd)] {
            let values: Vec<_> = values.iter().map(|&value| value as f32).collect();
            let rows = (values.len() as u64).min(CHUNK);
            file.create_dataset(name)
                .with_f32_data(&values)
                .with_chunks(&[rows])
                .with_shuffle()
                .with_deflate(DeflateLevel::One);
        }
        hdf_output::finish(file, output, None, fence)
    }

    /// Read a file whose identity the caller has verified.
    pub fn read(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        let (file, source) = source::open(file, observed, ReadMode::Contiguous, fence)?;
        let bytes = source.len();
        // RNAA 0.13.0 wrote 64-bit numbers without compression.
        let old = match scalar(&file, "rnaa_bootstrap_schema", bytes)? {
            1 => true,
            2 => false,
            _ => bail!("unsupported bootstrap summary schema"),
        };
        let samples = dataset(&file, "samples", integer(4), Some(1), bytes)?
            .data
            .read_u32_rows(0, 1)?[0];
        let column = |name: &str| -> Result<Vec<f64>> {
            let mut values = Vec::new();
            let mut windows = |rows: u64, read: &dyn Fn(u64, u64) -> Result<Vec<f64>>| {
                for start in (0..rows).step_by(WINDOW as usize) {
                    fence.poll()?;
                    values.extend(read(start, WINDOW.min(rows - start))?);
                }
                anyhow::Ok(())
            };
            if old {
                let column = dataset(&file, name, float(), None, bytes)?;
                windows(column.len, &|start, rows| {
                    source.decode(column.data.read_f64_rows(start, rows))
                })?;
            } else {
                let column = file.dataset(name)?;
                let shape = column.shape()?;
                let &[rows] = shape.as_slice() else {
                    bail!("invalid bootstrap summary");
                };
                // No compressed zero takes less than a thousandth of its size.
                if rows / 1024 > bytes {
                    bail!("invalid bootstrap summary");
                }
                windows(rows, &|start, rows| {
                    let values = source.decode(column.read_f32_rows(start, rows))?;
                    Ok(values.into_iter().map(f64::from).collect())
                })?;
            }
            Ok(values)
        };
        let summary = Self {
            samples,
            mean: column("mean")?,
            sd: column("sd")?,
        };
        source.finish_read(fence)?;
        summary.validate()?;
        Ok(summary)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summaries_are_exact_and_read_back() -> Result<()> {
        let samples = [[1.0, 0.0, 5.0], [3.0, 0.0, 5.0], [5.0, 0.0, 8.0]].map(Vec::from);
        let summary = BootstrapSummary::of(&samples)?;
        assert_eq!(summary.sd, [2.0, 0.0, 3_f64.sqrt()]);
        assert_eq!((summary.mean[0], summary.samples), (3.0, 3));
        let root = tempfile::tempdir()?;
        let path = root.path().join("summary.h5");
        summary.write(File::create(&path)?, &Fence::never())?;
        let read = |path| BootstrapSummary::read(File::open(path)?, None, &Fence::never());
        let stored = read(&path)?;
        assert_eq!((&stored.mean, stored.samples), (&summary.mean, 3));
        assert_eq!(stored.sd[2], f64::from(3_f64.sqrt() as f32));

        // A file of 0.13.0.
        let mut file = FileBuilder::new();
        file.create_dataset("rnaa_bootstrap_schema")
            .with_u32_data(&[1]);
        file.create_dataset("samples").with_u32_data(&[3]);
        file.create_dataset("mean").with_f64_data(&summary.mean);
        file.create_dataset("sd").with_f64_data(&summary.sd);
        file.finish_to(File::create(&path)?)?;
        assert_eq!(read(&path)?, summary);

        assert!(BootstrapSummary::of(&samples[..1]).is_err());
        let uneven = [vec![1.0], vec![1.0, 2.0]];
        assert!(BootstrapSummary::of(&uneven).is_err());
        std::fs::write(&path, b"no HDF5")?;
        assert!(read(&path).is_err());
        Ok(())
    }
}
