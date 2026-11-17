//! Bound metadata parsing before allocations and keep raw reads to row windows.
use anyhow::Result;
use hdf5_pure::{FileAccessProperties, FormatError, MetadataCacheConfig, ReadSeekSource, Source};
use std::{
    fs::File,
    io::Cursor,
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
};
const MAX_READ: usize = 64 * 1024;
const METADATA_BUDGET: u64 = 8 * 1024 * 1024;

struct BoundedSource {
    source: Box<dyn Source + Send + Sync>,
    metadata: AtomicU64,
    metadata_limit: u64,
    matrix_index: bool,
}
impl BoundedSource {
    fn bound(&self, offset: u64, len: usize) -> Result<(), FormatError> {
        if len > MAX_READ
            || offset
                .checked_add(len as u64)
                .is_none_or(|end| end > self.len())
        {
            return Err(FormatError::Source(
                "RNAA HDF5 read exceeds its bounded window or file".into(),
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
        if used > self.metadata_limit || len as u64 > self.metadata_limit - used {
            return Err(FormatError::Source(
                "RNAA HDF5 metadata exceeds its parse budget".into(),
            ));
        }
        let bytes = self.source.read_exact_at(offset, len)?;
        if self.matrix_index && bytes.starts_with(b"EAHD") {
            // Pin native EA geometry BEFORE the dependency uses its counters
            // to enumerate chunks or allocate index/coordinate vectors.
            if bytes.len() != 72 || bytes[4..12] != [0, 0, 8, 32, 4, 16, 4, 10] {
                return Err(FormatError::Source(
                    "unsupported native matrix chunk-index geometry".into(),
                ));
            }
            let elements = u64::from_le_bytes(bytes[44..52].try_into().expect("fixed EA header"));
            if elements > self.len().div_ceil(8192 * 4) {
                return Err(FormatError::Source(
                    "native matrix chunk index exceeds its physical file bound".into(),
                ));
            }
        }
        Ok(bytes)
    }
}

/// A file read in place: every read is followed by an `fstat` that must still
/// show the identity observed at open (inode, length, modification and change
/// times). A writer that modifies the file makes the next read fail instead of
/// returning mixed content, so callers no longer need a private copy.
struct PinnedFile {
    file: File,
    identity: Identity,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Identity {
    ino: u64,
    len: u64,
    mtime: (i64, i64),
    ctime: (i64, i64),
}

impl Identity {
    #[cfg(unix)]
    fn of(metadata: &std::fs::Metadata) -> Self {
        use std::os::unix::fs::MetadataExt;
        Self {
            ino: metadata.ino(),
            len: metadata.len(),
            mtime: (metadata.mtime(), metadata.mtime_nsec()),
            ctime: (metadata.ctime(), metadata.ctime_nsec()),
        }
    }
    #[cfg(not(unix))]
    fn of(metadata: &std::fs::Metadata) -> Self {
        Self {
            ino: 0,
            len: metadata.len(),
            mtime: (0, 0),
            ctime: (0, 0),
        }
    }
}

impl PinnedFile {
    fn new(file: File) -> Result<Self> {
        let identity = Identity::of(&file.metadata()?);
        Ok(Self { file, identity })
    }
    fn unchanged(&self) -> Result<(), FormatError> {
        let now = self
            .file
            .metadata()
            .map_err(|error| FormatError::Source(error.to_string()))?;
        if Identity::of(&now) != self.identity {
            return Err(FormatError::Source(
                "HDF5 input changed while it was being read".into(),
            ));
        }
        Ok(())
    }
}

impl Source for PinnedFile {
    fn len(&self) -> u64 {
        self.identity.len
    }
    #[cfg(unix)]
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<(), FormatError> {
        use std::os::unix::fs::FileExt;
        if offset
            .checked_add(buf.len() as u64)
            .is_none_or(|end| end > self.identity.len)
        {
            return Err(FormatError::Source(
                "HDF5 read past the end of the input".into(),
            ));
        }
        if let Err(error) = self.file.read_exact_at(buf, offset) {
            // A short read usually means a writer truncated the file: report
            // the identity change rather than the bare I/O symptom.
            self.unchanged()?;
            return Err(FormatError::Source(error.to_string()));
        }
        self.unchanged()
    }
    #[cfg(not(unix))]
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<(), FormatError> {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = &self.file;
        file.seek(SeekFrom::Start(offset))
            .and_then(|_| file.read_exact(buf))
            .map_err(|error| FormatError::Source(error.to_string()))?;
        self.unchanged()
    }
}

fn file_source(file: File) -> Result<Box<dyn Source + Send + Sync>> {
    Ok(Box::new(PinnedFile::new(file)?))
}

pub(crate) fn open(file: File) -> Result<hdf5_pure::File> {
    let source = BoundedSource {
        source: file_source(file)?,
        metadata: AtomicU64::new(0),
        metadata_limit: METADATA_BUDGET,
        matrix_index: false,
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
    fn native_chunk_geometry_and_counters_are_rejected_before_dependency_parsing() -> Result<()> {
        let make = |geometry: [u8; 8], elements: u64| -> Result<BoundedSource> {
            let mut bytes = vec![0; 72];
            bytes[..4].copy_from_slice(b"EAHD");
            bytes[4..12].copy_from_slice(&geometry);
            bytes[44..52].copy_from_slice(&elements.to_le_bytes());
            Ok(BoundedSource {
                source: Box::new(ReadSeekSource::new(Cursor::new(bytes))?),
                metadata: AtomicU64::new(0),
                metadata_limit: METADATA_BUDGET,
                matrix_index: true,
            })
        };
        let native = [0, 0, 8, 32, 4, 16, 4, 10];
        assert_eq!(make(native, 1)?.read_metadata_at(0, 72)?.len(), 72);
        assert!(
            make(native, u64::MAX)?
                .read_metadata_at(0, 72)
                .unwrap_err()
                .to_string()
                .contains("physical file bound")
        );
        for index in 0..native.len() {
            let mut geometry = native;
            geometry[index] = geometry[index].wrapping_add(1);
            assert!(
                make(geometry, 1)?
                    .read_metadata_at(0, 72)
                    .unwrap_err()
                    .to_string()
                    .contains("geometry")
            );
        }
        assert!(
            make(native, 1)?
                .read_metadata_at(0, 64)
                .unwrap_err()
                .to_string()
                .contains("geometry")
        );
        Ok(())
    }
    #[test]
    fn allocation_windows_and_cumulative_metadata_budget_are_enforced() -> Result<()> {
        let file = tempfile::tempfile()?;
        file.set_len((MAX_READ * 2) as u64)?;
        let source = BoundedSource {
            source: Box::new(ReadSeekSource::new(file)?),
            metadata: AtomicU64::new(0),
            metadata_limit: METADATA_BUDGET,
            matrix_index: false,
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

/// Share one mutex-protected file source between metadata decoding and direct
/// raw cell windows; duplicated OS file offsets never race across readers.
#[derive(Clone)]
pub(crate) struct MatrixSource(Arc<BoundedSource>);
impl Source for MatrixSource {
    fn len(&self) -> u64 {
        self.0.len()
    }
    fn read_at(&self, offset: u64, bytes: &mut [u8]) -> Result<(), FormatError> {
        self.0.read_at(offset, bytes)
    }
    fn read_exact_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        self.0.read_exact_at(offset, len)
    }
    fn read_metadata_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, FormatError> {
        self.0.read_metadata_at(offset, len)
    }
}
pub(crate) fn open_matrix(file: File) -> Result<(hdf5_pure::File, MatrixSource)> {
    let metadata_limit = METADATA_BUDGET + file.metadata()?.len() / 512;
    let source = MatrixSource(Arc::new(BoundedSource {
        source: file_source(file)?,
        metadata: AtomicU64::new(0),
        metadata_limit,
        matrix_index: true,
    }));
    let parsed = hdf5_pure::File::from_source_with_options(
        source.clone(),
        FileAccessProperties::new().with_metadata_cache(MetadataCacheConfig::new(2 * 1024 * 1024)),
    )?;
    Ok((parsed, source))
}

pub(crate) fn open_matrix_bytes(bytes: Vec<u8>) -> Result<(hdf5_pure::File, MatrixSource)> {
    let metadata_limit = METADATA_BUDGET + bytes.len() as u64 / 512;
    let source = MatrixSource(Arc::new(BoundedSource {
        source: Box::new(ReadSeekSource::new(Cursor::new(bytes))?),
        metadata: AtomicU64::new(0),
        metadata_limit,
        matrix_index: true,
    }));
    let file = hdf5_pure::File::from_source_with_options(
        source.clone(),
        FileAccessProperties::new().with_metadata_cache(MetadataCacheConfig::new(2 * 1024 * 1024)),
    )?;
    Ok((file, source))
}
