//! Bound metadata parsing before allocations and keep raw reads to row windows.
use crate::{chunked_h5::MAX_FILTERED_CHUNKS, matrix_h5::CELL_WINDOW};
use anyhow::{Context, Result, bail};
use hdf5_pure::{
    ContiguousStorage, Dataset, Datatype, DatatypeByteOrder, FileAccessProperties, FixedPointType,
    FloatingPointType, FormatError, Layout, MetadataCacheConfig, Source,
};
use rnaa_runtime::{
    Fence,
    error::{Condition, tag},
    file_identity::same_observation,
};
use std::{
    fs::{File, Metadata},
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
};
pub(crate) const MAX_RAW_READ: usize = 1024 * 1024;
const MAX_METADATA_READ: usize = 64 * 1024;
const METADATA_BUDGET: u64 = 8 * 1024 * 1024;
const MIN_FILTERED_RECORD_BYTES: u8 = 13;

fn chunked_metadata_budget(file_bytes: u64) -> u64 {
    METADATA_BUDGET + file_bytes / 512
}

fn chunk_index_limit(file_bytes: u64, record_bytes: Option<u8>) -> u64 {
    match record_bytes {
        None => file_bytes.div_ceil(CELL_WINDOW * 4),
        Some(width) => (file_bytes / u64::from(width)).min(MAX_FILTERED_CHUNKS),
    }
}

pub(crate) fn chunked_inspection_memory(file_bytes: u64) -> u64 {
    let entries = chunk_index_limit(file_bytes, None).max(chunk_index_limit(
        file_bytes,
        Some(MIN_FILTERED_RECORD_BYTES),
    ));
    // Allow for metadata reads, cache and decode buffers. Per index entry,
    // cover the parser's raw records, public chunks and their coordinates,
    // vector capacity growth, curated spans and physical overlap checks.
    chunked_metadata_budget(file_bytes) + 16 * 1024 * 1024 + entries * 512
}

pub(crate) fn integer(size: u32) -> Datatype {
    Datatype::FixedPoint(match size {
        1 => FixedPointType::u8(),
        4 => FixedPointType::u32(),
        8 => FixedPointType::u64(),
        _ => unreachable!("RNAA schemas only use u8, u32 and u64 integer datasets"),
    })
}

pub(crate) fn float() -> Datatype {
    Datatype::FloatingPoint(FloatingPointType::ieee754_binary64(
        DatatypeByteOrder::LittleEndian,
    ))
}

pub(crate) fn scalar(file: &hdf5_pure::File, name: &str, bytes: u64) -> Result<u32> {
    Ok(dataset(file, name, integer(4), Some(1), bytes)?
        .data
        .read_rows::<u32>(0..1)?[0])
}

pub(crate) struct ContiguousDataset {
    pub data: Dataset,
    pub address: u64,
    pub len: u64,
}

/// The size of one element of a number.
pub(crate) fn element_bytes(datatype: &Datatype) -> Result<u64> {
    let size = datatype
        .fixed_size()
        .context("HDF5 data without a fixed size")?;
    Ok(size.get().into())
}

/// Check the type, element count and physical extent before reading an array.
pub(crate) fn dataset(
    file: &hdf5_pure::File,
    name: &str,
    datatype: Datatype,
    count: Option<u64>,
    file_bytes: u64,
) -> Result<ContiguousDataset> {
    let data = file
        .dataset(name)
        .with_context(|| format!("missing native HDF5 dataset {name}"))?;
    let shape = data.shape()?;
    if data.datatype()? != datatype
        || shape.len() != 1
        || count.is_some_and(|n| shape[0] != n)
        || !data.filters()?.is_empty()
    {
        bail!("invalid native HDF5 dataset type, shape or filters: {name}");
    }
    let expected = shape[0]
        .checked_mul(element_bytes(&datatype)?)
        .context("native HDF5 dataset size overflow")?;
    let address = match data.layout()? {
        Layout::Contiguous {
            storage: ContiguousStorage::Allocated(address),
            size,
        } if size == expected
            && address
                .get()
                .checked_add(size)
                .is_some_and(|end| end <= file_bytes) =>
        {
            address.get()
        }
        Layout::Contiguous {
            storage: ContiguousStorage::Unallocated,
            size: 0,
        } if expected == 0 => 0,
        _ => bail!("native HDF5 dataset must have contiguous storage within its file: {name}"),
    };
    Ok(ContiguousDataset {
        data,
        address,
        len: shape[0],
    })
}

/// One descriptor with bounded read windows and a shared metadata budget.
#[derive(Clone)]
pub(crate) struct HdfSource(Arc<BoundedSource>);

struct BoundedSource {
    file: File,
    observed: Metadata,
    changed: AtomicBool,
    #[cfg(not(unix))]
    read_lock: std::sync::Mutex<()>,
    metadata: AtomicU64,
    metadata_limit: u64,
    matrix_index: bool,
}

impl BoundedSource {
    fn bound(&self, offset: u64, len: usize) -> Result<(), FormatError> {
        if len > MAX_RAW_READ
            || offset
                .checked_add(len as u64)
                .is_none_or(|end| end > self.observed.len())
        {
            return Err(FormatError::Source(
                "RNAA HDF5 read exceeds its bounded window or file".into(),
            ));
        }
        Ok(())
    }

    fn unchanged(&self) -> Result<(), FormatError> {
        let now = self
            .file
            .metadata()
            .map_err(|error| FormatError::Source(error.to_string()))?;
        if self.changed.load(Ordering::Relaxed) || !same_observation(&self.observed, &now) {
            self.changed.store(true, Ordering::Relaxed);
            return Err(FormatError::Source(
                "HDF5 input changed while it was being read".into(),
            ));
        }
        Ok(())
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<(), FormatError> {
        #[cfg(unix)]
        let result = {
            use std::os::unix::fs::FileExt;
            self.file.read_exact_at(buf, offset)
        };
        #[cfg(not(unix))]
        let _read = self
            .read_lock
            .lock()
            .map_err(|error| FormatError::Source(error.to_string()))?;
        #[cfg(not(unix))]
        let result = {
            use std::io::{Read, Seek, SeekFrom};
            let mut file = &self.file;
            file.seek(SeekFrom::Start(offset))
                .and_then(|_| file.read_exact(buf))
        };
        // Report an identity change before an I/O symptom such as truncation.
        self.unchanged()?;
        result.map_err(|error| FormatError::Source(error.to_string()))
    }

    fn read_bytes(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        let mut bytes = vec![0; len];
        self.read_at(offset, &mut bytes)?;
        Ok(bytes)
    }
}

impl Source for HdfSource {
    fn len(&self) -> u64 {
        self.0.observed.len()
    }

    fn read_at(&self, offset: u64, bytes: &mut [u8]) -> Result<(), FormatError> {
        self.0.bound(offset, bytes.len())?;
        self.0.read_at(offset, bytes)
    }

    fn read_exact_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        self.0.bound(offset, len)?;
        self.0.read_bytes(offset, len)
    }

    fn read_metadata_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        if len > MAX_METADATA_READ {
            return Err(FormatError::Source(
                "RNAA HDF5 metadata read exceeds its bounded window".into(),
            ));
        }
        let inner = &self.0;
        inner.bound(offset, len)?;
        let used = inner.metadata.fetch_add(len as u64, Ordering::Relaxed);
        if used > inner.metadata_limit || len as u64 > inner.metadata_limit - used {
            return Err(FormatError::Source(
                "RNAA HDF5 metadata exceeds its parse budget".into(),
            ));
        }
        let bytes = inner.read_bytes(offset, len)?;
        rnaa_runtime::metrics::add(
            rnaa_runtime::metrics::Counter::Hdf5MetadataBytes,
            len as u64,
        );
        if inner.matrix_index && bytes.starts_with(b"EAHD") {
            // Pin native EA geometry BEFORE the dependency uses its counters
            // to enumerate chunks or allocate index/coordinate vectors.
            if bytes.len() != 72 || bytes[4] != 0 || bytes[7..12] != [32, 4, 16, 4, 10] {
                return Err(FormatError::Source(
                    "unsupported native matrix chunk-index geometry".into(),
                ));
            }
            let record_bytes = match (bytes[5], bytes[6]) {
                (0, 8) => None,
                // Filtered records have an address, encoded byte count and filter mask.
                (1, width @ MIN_FILTERED_RECORD_BYTES..=20) => Some(width),
                _ => {
                    return Err(FormatError::Source(
                        "unsupported native matrix chunk-index geometry".into(),
                    ));
                }
            };
            let elements = u64::from_le_bytes(bytes[44..52].try_into().expect("fixed EA header"));
            if elements > chunk_index_limit(self.len(), record_bytes) {
                return Err(FormatError::Source(
                    "native matrix chunk index exceeds its physical file bound".into(),
                ));
            }
        }
        Ok(bytes)
    }
}

impl HdfSource {
    fn new(file: File, observed: Option<&Metadata>, mode: ReadMode) -> Result<Self> {
        let current = file.metadata()?;
        if !same_observation(observed.unwrap_or(&current), &current) {
            return Err(
                Condition::InputChanged.with_message("HDF5 input changed before it was read")
            );
        }
        let metadata_limit = match mode {
            ReadMode::Contiguous => METADATA_BUDGET,
            ReadMode::Chunked => chunked_metadata_budget(current.len()),
            ReadMode::Projection => 512 * 1024,
        };
        Ok(Self(Arc::new(BoundedSource {
            file,
            observed: current,
            changed: AtomicBool::new(false),
            #[cfg(not(unix))]
            read_lock: std::sync::Mutex::new(()),
            metadata: AtomicU64::new(0),
            metadata_limit,
            matrix_index: matches!(mode, ReadMode::Chunked),
        })))
    }

    pub(crate) fn verify(&self) -> Result<()> {
        self.decode(self.0.unchanged())
    }

    pub(crate) fn finish_read(&self, fence: &Fence<'_>) -> Result<()> {
        fence.poll()?;
        self.verify()
    }

    pub(crate) fn read_exact_at(&self, offset: u64, len: usize) -> Result<Vec<u8>> {
        self.decode(Source::read_exact_at(self, offset, len))
    }

    // The HDF5 Source trait carries diagnostics as strings. Recover the typed
    // condition from the descriptor that reported the mismatch.
    pub(crate) fn decode<T>(&self, result: Result<T, impl Into<anyhow::Error>>) -> Result<T> {
        result.map_err(|error| {
            if self.0.changed.load(Ordering::Relaxed) {
                tag(error.into(), Condition::InputChanged)
            } else {
                error.into()
            }
        })
    }
}
#[derive(Clone, Copy)]
pub(crate) enum ReadMode {
    Contiguous,
    Chunked,
    Projection,
}

pub(crate) fn open(
    file: File,
    observed: Option<&Metadata>,
    mode: ReadMode,
    fence: &Fence<'_>,
) -> Result<(hdf5_pure::File, HdfSource)> {
    fence.poll()?;
    let source = HdfSource::new(file, observed, mode)?;
    // Projection reads headers and offsets without walking chunk indices.
    let cache_bytes = if matches!(mode, ReadMode::Projection) {
        128 * 1024
    } else {
        2 * 1024 * 1024
    };
    let file = source.decode(hdf5_pure::File::from_source_with_options(
        source.clone(),
        FileAccessProperties::new().with_metadata_cache(MetadataCacheConfig::new(cache_bytes)),
    ))?;
    Ok((file, source))
}

#[cfg(test)]
pub(crate) fn fixture_file(bytes: &[u8]) -> Result<File> {
    use std::io::{Seek, Write};

    let mut file = tempfile::tempfile()?;
    file.write_all(bytes)?;
    file.rewind()?;
    Ok(file)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    #[test]
    fn native_chunk_geometry_and_counters_are_rejected_before_dependency_parsing() -> Result<()> {
        let make = |geometry: [u8; 8], elements: u64| -> Result<HdfSource> {
            let mut bytes = vec![0; 72];
            bytes[..4].copy_from_slice(b"EAHD");
            bytes[4..12].copy_from_slice(&geometry);
            bytes[44..52].copy_from_slice(&elements.to_le_bytes());
            let mut file = tempfile::tempfile()?;
            file.write_all(&bytes)?;
            HdfSource::new(file, None, ReadMode::Chunked)
        };
        let native = [0, 0, 8, 32, 4, 16, 4, 10];
        assert_eq!(make(native, 1)?.read_metadata_at(0, 72)?.len(), 72);
        assert!(matches!(
            make(native, u64::MAX)?.read_metadata_at(0, 72),
            Err(FormatError::Source(_))
        ));
        for index in 0..native.len() {
            let mut geometry = native;
            geometry[index] = geometry[index].wrapping_add(1);
            assert!(matches!(
                make(geometry, 1)?.read_metadata_at(0, 72),
                Err(FormatError::Source(_))
            ));
        }
        assert!(matches!(
            make(native, 1)?.read_metadata_at(0, 64),
            Err(FormatError::Source(_))
        ));
        let filtered = [0, 1, 15, 32, 4, 16, 4, 10];
        assert_eq!(make(filtered, 4)?.read_metadata_at(0, 72)?.len(), 72);
        assert!(make(filtered, 5)?.read_metadata_at(0, 72).is_err());
        Ok(())
    }
    #[test]
    fn allocation_windows_and_cumulative_metadata_budget_are_enforced() -> Result<()> {
        let file = tempfile::tempfile()?;
        file.set_len((MAX_RAW_READ * 2) as u64)?;
        let source = HdfSource::new(file, None, ReadMode::Contiguous)?;
        assert_eq!(source.read_exact_at(0, MAX_RAW_READ)?.len(), MAX_RAW_READ);
        assert!(source.read_exact_at(0, MAX_RAW_READ + 1).is_err());
        assert!(source.read_exact_at(u64::MAX, 2).is_err());
        assert!(source.read_metadata_at(0, MAX_METADATA_READ + 1).is_err());
        for _ in 0..METADATA_BUDGET / MAX_METADATA_READ as u64 {
            assert_eq!(
                source.read_metadata_at(0, MAX_METADATA_READ)?.len(),
                MAX_METADATA_READ
            );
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
