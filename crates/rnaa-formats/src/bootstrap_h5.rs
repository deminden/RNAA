//! Spread of the bootstrap samples of one run, a value per transcript in the
//! row order of its abundance file.
use crate::{
    hdf_output,
    hdf_source::{self as source, ReadMode, dataset, float, integer, scalar},
};
use anyhow::{Result, bail};
use hdf5_pure::{FileBuilder, Source};
use rnaa_runtime::Fence;
use std::{
    fs::{File, Metadata},
    io::Write,
};

const WINDOW: u64 = 64 * 1024;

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
            .with_u32_data(&[1]);
        file.create_dataset("samples")
            .with_u32_data(&[self.samples]);
        file.create_dataset("mean").with_f64_data(&self.mean);
        file.create_dataset("sd").with_f64_data(&self.sd);
        hdf_output::finish(file, output, None, fence)
    }

    /// Read a file whose identity the caller has verified.
    pub fn read(file: File, observed: Option<&Metadata>, fence: &Fence<'_>) -> Result<Self> {
        let (file, source) = source::open(file, observed, ReadMode::Contiguous, fence)?;
        let bytes = source.len();
        if scalar(&file, "rnaa_bootstrap_schema", bytes)? != 1 {
            bail!("unsupported bootstrap summary schema");
        }
        let samples = dataset(&file, "samples", integer(4), Some(1), bytes)?
            .data
            .read_u32_rows(0, 1)?[0];
        let mean = dataset(&file, "mean", float(), None, bytes)?;
        let transcripts = mean.len;
        let sd = dataset(&file, "sd", float(), Some(transcripts), bytes)?;
        let column = |data: hdf5_pure::Dataset| -> Result<Vec<f64>> {
            let mut values = Vec::with_capacity(transcripts.try_into()?);
            for start in (0..transcripts).step_by(WINDOW as usize) {
                fence.poll()?;
                let rows = WINDOW.min(transcripts - start);
                values.extend(source.decode(data.read_f64_rows(start, rows))?);
            }
            Ok(values)
        };
        let summary = Self {
            samples,
            mean: column(mean.data)?,
            sd: column(sd.data)?,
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
        assert_eq!(read(&path)?, summary);

        assert!(BootstrapSummary::of(&samples[..1]).is_err());
        let uneven = [vec![1.0], vec![1.0, 2.0]];
        assert!(BootstrapSummary::of(&uneven).is_err());
        std::fs::write(&path, b"no HDF5")?;
        assert!(read(&path).is_err());
        Ok(())
    }
}
