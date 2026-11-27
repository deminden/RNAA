//! Sparse edge tables preserve the TSV stream in bounded HDF5 byte chunks.
use crate::{
    chunked_h5::{
        ChunkLayout, ChunkOutput, ChunkSpan, MAX_FILTERED_CHUNKS, chunk_storage_bound,
        extendible_chunks,
    },
    hdf_source::{self, HdfSource, ReadMode, integer, scalar},
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, FileBuilder, FilterId, Source};
use rnaa_runtime::{
    Fence,
    error::{Condition, probe_io_error},
};
use std::{
    fs::File,
    fs::Metadata,
    io::{self, Write},
    path::Path,
};

const CHUNK_BYTES: u64 = 64 * 1024;

/// Working memory for inspecting and streaming the verified edge container.
pub fn inspection_memory(file_bytes: u64) -> u64 {
    hdf_source::chunked_inspection_memory(file_bytes)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdgePlan {
    decoded_bytes: u64,
    metadata_bytes: u64,
    output_bytes: u64,
    deflate: bool,
}

impl EdgePlan {
    pub fn new(decoded_bytes: u64) -> Result<Self> {
        let chunks = decoded_bytes.div_ceil(CHUNK_BYTES);
        if chunks == 0 || chunks > u32::MAX as u64 {
            bail!("sparse edge table exceeds its native index capacity");
        }
        let deflate = chunks <= MAX_FILTERED_CHUNKS;
        let metadata_bytes = chunks * 128 + 64 * 1024;
        let output_bytes = chunks
            .checked_mul(chunk_output_bytes(deflate))
            .and_then(|bytes| bytes.checked_add(metadata_bytes * 2))
            .context("sparse edge table output estimate overflow")?;
        Ok(Self {
            decoded_bytes,
            metadata_bytes,
            output_bytes,
            deflate,
        })
    }

    pub fn decoded_bytes(self) -> u64 {
        self.decoded_bytes
    }

    pub fn output_bytes(self) -> u64 {
        self.output_bytes
    }

    pub fn working_bytes(self) -> u64 {
        8 * 1024 * 1024 + self.metadata_bytes * 2
    }
}

fn chunk_output_bytes(deflate: bool) -> u64 {
    chunk_storage_bound(CHUNK_BYTES, deflate)
}

/// Append full chunks with a bounded buffer, then write the final partial chunk.
pub struct EdgeWriter<'a> {
    output: ChunkOutput,
    plan: EdgePlan,
    written: u64,
    fence: &'a Fence<'a>,
    poisoned: bool,
}

impl<'a> EdgeWriter<'a> {
    pub fn create(path: &Path, plan: EdgePlan, fence: &'a Fence<'a>) -> Result<Self> {
        fence.poll()?;
        let mut initial = FileBuilder::new();
        initial
            .create_dataset("rnaa_edges_schema")
            .with_u32_data(&[1]);
        let values = initial.create_dataset("tsv_bytes");
        values.with_u8_data(&[]);
        extendible_chunks(values, CHUNK_BYTES, plan.deflate);
        let output = ChunkOutput::create(
            path,
            initial,
            1024 * 1024,
            ("tsv_bytes", CHUNK_BYTES as usize),
            plan.output_bytes,
            chunk_output_bytes(plan.deflate) + plan.metadata_bytes,
            "sparse edge table",
        )?;
        Ok(Self {
            output,
            plan,
            written: 0,
            fence,
            poisoned: false,
        })
    }

    pub fn finish(mut self) -> Result<()> {
        self.fence.check_now()?;
        if self.poisoned || self.written == 0 {
            bail!("sparse edge table output is incomplete");
        }
        self.output.flush_chunk(self.fence)?;
        self.output.close()?;
        self.fence.poll()
    }
}

impl Write for EdgeWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.poisoned {
            return Err(io::Error::other("sparse edge table writer already failed"));
        }
        let count = bytes.len().min(self.output.remaining_chunk_bytes());
        if count as u64 > self.plan.decoded_bytes - self.written {
            self.poisoned = true;
            return Err(probe_io_error(
                Condition::ResourceRefused
                    .with_message("sparse edge table exceeds its decoded byte limit"),
            ));
        }
        if let Err(error) = self.output.append(&bytes[..count], self.fence) {
            self.poisoned = true;
            return Err(probe_io_error(error));
        }
        self.written += count as u64;
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        // Keep a partial chunk buffered until finish so appends never rewrite it.
        self.fence.poll().map_err(probe_io_error)
    }
}

fn layout(file: &hdf5_pure::File, bytes: u64) -> Result<(Dataset, ChunkLayout)> {
    if scalar(file, "rnaa_edges_schema", bytes)? != 1 {
        bail!("unsupported native sparse edge schema");
    }
    let data = file.dataset("tsv_bytes")?;
    let filtered = match data.filters()?.as_slice() {
        [] => false,
        [FilterId::Deflate] => true,
        _ => bail!("unsupported native sparse edge filter"),
    };
    let layout = ChunkLayout::check(&data, None, CHUNK_BYTES, integer(1), filtered, bytes)?;
    Ok((data, layout))
}

/// Read a verified edge table as ordinary TSV. Only the current chunk and its
/// encoded bytes are decoded at a time, including when reads split a record.
pub struct EdgeReader<'a> {
    source: HdfSource,
    chunks: Vec<ChunkSpan>,
    chunk: Vec<u8>,
    position: u64,
    bytes: u64,
    fence: &'a Fence<'a>,
}

impl<'a> EdgeReader<'a> {
    pub fn from_verified_file(
        file: File,
        observed: &Metadata,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        let (file, source) = hdf_source::open(file, Some(observed), ReadMode::Chunked, fence)?;
        let (data, layout) = layout(&file, source.len())?;
        let chunks = layout.index(&data, source.len(), fence)?;
        source.finish_read(fence)?;
        Ok(Self {
            source,
            chunks,
            chunk: Vec::new(),
            position: 0,
            bytes: layout.elements,
            fence,
        })
    }

    pub fn decoded_bytes(&self) -> u64 {
        self.bytes
    }

    pub fn read_checked(&mut self, output: &mut [u8]) -> Result<usize> {
        if output.is_empty() || self.position == self.bytes {
            return Ok(0);
        }
        let offset = (self.position % CHUNK_BYTES) as usize;
        if offset == 0 {
            self.fence.poll()?;
            let index = usize::try_from(self.position / CHUNK_BYTES)?;
            self.chunk = self.chunks[index].read(&self.source, CHUNK_BYTES as usize)?;
        }
        let available = (self.bytes - self.position).min(CHUNK_BYTES - offset as u64) as usize;
        let count = available.min(output.len());
        output[..count].copy_from_slice(&self.chunk[offset..offset + count]);
        self.position += count as u64;
        Ok(count)
    }

    pub fn finish(self) -> Result<()> {
        if self.position != self.bytes {
            bail!("native sparse edge table was not fully consumed");
        }
        self.source.finish_read(self.fence)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_runtime::error::condition;

    #[test]
    fn edge_writer_enforces_the_logical_budget_and_supports_the_raw_layout() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("edges.h5");
        let fence = Fence::never();
        let mut limited = EdgeWriter::create(&path, EdgePlan::new(4)?, &fence)?;
        let error = limited.write_all(b"header\n").unwrap_err();
        assert_eq!(condition(&error.into()), Some(Condition::ResourceRefused));
        assert!(limited.finish().is_err());

        let plan = EdgePlan::new(MAX_FILTERED_CHUNKS * CHUNK_BYTES + 1)?;
        let mut writer = EdgeWriter::create(&path, plan, &fence)?;
        let payload = vec![b'a'; CHUNK_BYTES as usize + 13];
        writer.write_all(&payload)?;
        writer.finish()?;

        let file = hdf5_pure::File::open(&path)?;
        assert!(file.dataset("tsv_bytes")?.filters()?.is_empty());
        let file = File::open(path)?;
        let metadata = file.metadata()?;
        let mut reader = EdgeReader::from_verified_file(file, &metadata, &fence)?;
        let mut decoded = vec![0; payload.len()];
        let mut offset = 0;
        while offset < decoded.len() {
            let count = reader.read_checked(&mut decoded[offset..])?;
            assert_ne!(count, 0);
            offset += count;
        }
        reader.finish()?;
        assert_eq!(decoded, payload);
        Ok(())
    }
}
