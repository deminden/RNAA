//! Bound metadata parsing before allocations and keep raw reads to row windows.
use anyhow::Result;
use hdf5_pure::{FileAccessProperties, FormatError, MetadataCacheConfig, ReadSeekSource, Source};
use std::{
    fs::File,
    sync::atomic::{AtomicU64, Ordering},
};
const MAX_READ: usize = 64 * 1024;
const METADATA_BUDGET: u64 = 8 * 1024 * 1024;

struct BoundedSource {
    source: ReadSeekSource<File>,
    metadata: AtomicU64,
}
impl BoundedSource {
    fn bound(&self, offset: u64, len: usize) -> Result<(), FormatError> {
        if len > MAX_READ
            || offset
                .checked_add(len as u64)
                .is_none_or(|end| end > self.len())
        {
            return Err(FormatError::Source(
                "RNAA quant HDF5 read exceeds its bounded window or file".into(),
            ));
        }
        Ok(())
    }
}
impl Source for BoundedSource {
    fn len(&self) -> u64 {
        self.source.len()
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<(), FormatError> {
        self.bound(offset, buf.len())?;
        self.source.read_at(offset, buf)
    }
    fn read_exact_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        self.bound(offset, len)?;
        self.source.read_exact_at(offset, len)
    }
    fn read_metadata_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        self.bound(offset, len)?;
        let used = self.metadata.fetch_add(len as u64, Ordering::Relaxed);
        if used > METADATA_BUDGET || len as u64 > METADATA_BUDGET - used {
            return Err(FormatError::Source(
                "RNAA quant HDF5 metadata exceeds its parse budget".into(),
            ));
        }
        self.source.read_exact_at(offset, len)
    }
}

pub(super) fn open(file: File) -> Result<hdf5_pure::File> {
    let source = BoundedSource {
        source: ReadSeekSource::new(file)?,
        metadata: AtomicU64::new(0),
    };
    Ok(hdf5_pure::File::from_source_with_options(
        source,
        FileAccessProperties::new().with_metadata_cache(MetadataCacheConfig::new(2 * 1024 * 1024)),
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn allocation_windows_and_cumulative_metadata_budget_are_enforced() -> Result<()> {
        let file = tempfile::tempfile()?;
        file.set_len((MAX_READ * 2) as u64)?;
        let source = BoundedSource {
            source: ReadSeekSource::new(file)?,
            metadata: AtomicU64::new(0),
        };
        assert!(source.read_exact_at(0, MAX_READ + 1).is_err());
        assert!(source.read_exact_at(u64::MAX, 2).is_err());
        for _ in 0..METADATA_BUDGET / MAX_READ as u64 {
            assert_eq!(source.read_metadata_at(0, MAX_READ)?.len(), MAX_READ);
        }
        assert!(source.read_metadata_at(0, 1).is_err());
        assert_eq!(
            source.read_exact_at(0, 1)?,
            [0],
            "raw row windows do not consume metadata budget"
        );
        Ok(())
    }
}
