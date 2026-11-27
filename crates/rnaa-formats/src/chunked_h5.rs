//! Bounded numeric and byte-array chunks shared by the native HDF5 formats.
use crate::hdf_source::HdfSource;
use anyhow::{Result, bail};
use flate2::{Decompress, FlushDecompress, Status};
use hdf5_pure::{
    ChunkIndex, Dataset, DatasetBuilder, Datatype, DeflateLevel, FileAccessProperties, FileBuilder,
    FilterDisposition, Layout, MaxExtent, MemoryStrategy, MetadataCacheConfig, SyncPolicy,
};
use rnaa_runtime::{Fence, error::Condition};
use std::{
    fs,
    path::{Path, PathBuf},
};

/// Keep filtered index enumeration within the fixed inspection allowance even
/// when the physical matrix is much smaller than its decoded extent.
pub(crate) const MAX_FILTERED_CHUNKS: u64 = 65_536;
/// Bound the pinned compressor's expansion for native 32–64 KiB chunks.
/// Deflate literals may take up to 15 bits each. Leave room for headers,
/// including the compressor's Huffman tables and zlib framing.
pub(crate) fn chunk_storage_bound(raw_bytes: u64, filtered: bool) -> u64 {
    if filtered {
        raw_bytes * 2 + 1024
    } else {
        raw_bytes
    }
}

pub(crate) fn extendible_chunks(data: &mut DatasetBuilder, elements: u64, deflate: bool) {
    data.with_shape(&[0])
        .with_maxshape(&[MaxExtent::Unlimited])
        .with_chunks(&[elements]);
    if deflate {
        data.with_deflate(DeflateLevel::One);
    }
}

pub(crate) struct ChunkSpan {
    pub address: u64,
    pub bytes: u32,
    pub deflated: bool,
}

impl ChunkSpan {
    pub fn read(&self, source: &HdfSource, decoded_size: usize) -> Result<Vec<u8>> {
        let stored = source.read_exact_at(self.address, self.bytes as usize)?;
        if self.deflated {
            return inflate_chunk(&stored, decoded_size);
        }
        Ok(stored)
    }
}

/// Append to an unpublished staging file only after checking its disk limit.
pub(crate) struct ChunkOutput {
    pub file: hdf5_pure::File,
    values: Dataset,
    pending: Vec<u8>,
    chunk_bytes: usize,
    path: PathBuf,
    limit: u64,
    append_bound: u64,
    label: &'static str,
}

impl ChunkOutput {
    pub fn create(
        path: &Path,
        initial: FileBuilder,
        cache_bytes: usize,
        (dataset, chunk_bytes): (&str, usize),
        limit: u64,
        append_bound: u64,
        label: &'static str,
    ) -> Result<Self> {
        initial.finish_to(fs::File::create(path)?)?;
        let file = hdf5_pure::File::open_rw_with_options(
            path,
            FileAccessProperties::new()
                .with_memory_strategy(MemoryStrategy::Bounded)
                .with_metadata_cache(MetadataCacheConfig::new(cache_bytes))
                .with_sync_policy(SyncPolicy::OnClose),
        )?;
        let values = file.dataset(dataset)?;
        Ok(Self {
            file,
            values,
            pending: Vec::with_capacity(chunk_bytes),
            chunk_bytes,
            path: path.into(),
            limit,
            append_bound,
            label,
        })
    }

    pub fn reserve(&self, bytes: u64) -> Result<()> {
        if fs::metadata(&self.path)?
            .len()
            .checked_add(bytes)
            .is_none_or(|end| end > self.limit)
        {
            return Err(Condition::ResourceRefused.with_message(format!(
                "{} output exceeds its reserved byte limit",
                self.label
            )));
        }
        Ok(())
    }

    pub fn remaining_chunk_bytes(&self) -> usize {
        self.chunk_bytes - self.pending.len()
    }

    pub fn append(&mut self, bytes: &[u8], fence: &Fence<'_>) -> Result<()> {
        debug_assert!(bytes.len() <= self.remaining_chunk_bytes());
        self.pending.extend_from_slice(bytes);
        if self.remaining_chunk_bytes() == 0 {
            self.flush_chunk(fence)?;
        }
        Ok(())
    }

    pub fn flush_chunk(&mut self, fence: &Fence<'_>) -> Result<()> {
        if self.pending.is_empty() {
            return Ok(());
        }
        fence.poll()?;
        self.reserve(self.append_bound)?;
        self.values.append_raw(&self.pending)?;
        self.pending.clear();
        fence.poll()
    }

    pub fn close(self) -> Result<()> {
        drop(self.values);
        self.file.close()?;
        if fs::metadata(self.path)?.len() > self.limit {
            return Err(Condition::ResourceRefused.with_message(format!(
                "{} output exceeded its reserved byte limit",
                self.label
            )));
        }
        Ok(())
    }
}

pub(crate) struct ChunkLayout {
    pub elements: u64,
    pub chunk_elements: u64,
    pub element_bytes: u64,
    pub filtered: bool,
}

impl ChunkLayout {
    /// Check the logical extent before HDF5 can enumerate its physical chunks.
    pub fn check(
        data: &Dataset,
        expected_elements: Option<u64>,
        chunk_elements: u64,
        datatype: Datatype,
        filtered: bool,
        file_bytes: u64,
    ) -> Result<Self> {
        let shape = data.shape()?;
        let &[elements] = shape.as_slice() else {
            bail!("native chunked HDF5 data must be one-dimensional");
        };
        let element_bytes = datatype.type_size() as u64;
        if elements == 0
            || expected_elements.is_some_and(|expected| elements != expected)
            || elements
                .checked_mul(element_bytes)
                .is_none_or(|bytes| !filtered && bytes > file_bytes)
            || (filtered && elements.div_ceil(chunk_elements) > MAX_FILTERED_CHUNKS)
            || data.datatype()? != datatype
            || !matches!(data.layout()?, Layout::Chunked { chunk_shape, index: ChunkIndex::ExtensibleArray }
                if chunk_shape == [chunk_elements])
        {
            bail!("invalid native HDF5 data type, extent or chunk layout");
        }
        Ok(Self {
            elements,
            chunk_elements,
            element_bytes,
            filtered,
        })
    }

    pub fn index(&self, data: &Dataset, bytes: u64, fence: &Fence<'_>) -> Result<Vec<ChunkSpan>> {
        let chunk_count = self.elements.div_ceil(self.chunk_elements);
        let raw_bytes = self.chunk_elements * self.element_bytes;
        let filtered = self.filtered;
        let stored = data.chunks()?;
        if stored.len() as u64 != chunk_count {
            bail!("native dataset must allocate every chunk");
        }
        let mut chunks = Vec::with_capacity(stored.len());
        let mut end = 0;
        for (i, chunk) in stored.into_iter().enumerate() {
            fence.check()?;
            let deflated = match chunk.filters().filter(0) {
                None if !filtered => false,
                Some((_, FilterDisposition::Applied)) if filtered => true,
                Some((filter, FilterDisposition::Skipped)) if filtered && filter.is_optional() => {
                    false
                }
                Some((_, FilterDisposition::BypassedRaw)) if filtered => false,
                _ => bail!("unsupported native dataset chunk filter disposition"),
            };
            let size = chunk.storage_size;
            let valid_size = if deflated {
                (1..=chunk_storage_bound(raw_bytes, true)).contains(&size)
            } else {
                size == raw_bytes
            };
            if chunk.offset != [i as u64 * self.chunk_elements]
                || !valid_size
                || chunk.filters().uninterpreted_bits() != 0
                || (!filtered && chunk.address < end)
                || chunk.address.checked_add(size).is_none_or(|n| n > bytes)
            {
                bail!(
                    "invalid native dataset chunk {i}: offset {:?}, stored {size}, address {}, previous end {end}, file {bytes}, deflated {deflated}",
                    chunk.offset,
                    chunk.address
                );
            }
            end = chunk.address + size;
            chunks.push(ChunkSpan {
                address: chunk.address,
                bytes: u32::try_from(size)?,
                deflated,
            });
        }
        if filtered {
            // The editor can reuse free extents for compressed chunks. Check
            // physical overlap independently of the logical chunk order.
            let mut physical = chunks.iter().collect::<Vec<_>>();
            physical.sort_unstable_by_key(|span| span.address);
            if physical
                .windows(2)
                .any(|pair| pair[0].address + u64::from(pair[0].bytes) > pair[1].address)
            {
                bail!("overlapping native dataset chunks");
            }
        }
        Ok(chunks)
    }
}

fn inflate_chunk(encoded: &[u8], size: usize) -> Result<Vec<u8>> {
    // The declared chunk shape sets the sole output allocation. One extra byte
    // lets the decoder distinguish an exact chunk from an oversized stream.
    let mut decoded = vec![0; size + 1];
    let mut decoder = Decompress::new(true);
    if decoder.decompress(encoded, &mut decoded, FlushDecompress::Finish)? != Status::StreamEnd
        || decoder.total_in() != encoded.len() as u64
        || decoder.total_out() != size as u64
    {
        bail!("native dataset Deflate chunk does not match its declared size");
    }
    decoded.truncate(size);
    Ok(decoded)
}

#[cfg(test)]
mod chunk_tests {
    use super::*;
    use flate2::{Compression, write::ZlibEncoder};
    use std::io::Write;

    #[test]
    fn deflate_requires_one_complete_chunk_at_the_expected_size() -> Result<()> {
        let mut compressor = ZlibEncoder::new(Vec::new(), Compression::fast());
        compressor.write_all(b"values")?;
        let mut encoded = compressor.finish()?;
        assert_eq!(inflate_chunk(&encoded, 6)?, b"values");
        assert!(inflate_chunk(&encoded, 5).is_err());
        assert!(inflate_chunk(&encoded, 7).is_err());
        encoded.push(0);
        assert!(inflate_chunk(&encoded, 6).is_err());
        encoded.truncate(encoded.len() - 2);
        assert!(inflate_chunk(&encoded, 6).is_err());
        Ok(())
    }
}
