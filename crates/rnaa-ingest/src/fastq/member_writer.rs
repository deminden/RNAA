//! Write FASTQ as independent gzip members that record their size.
//!
//! Members are compressed on worker threads in rotation and written by the
//! caller in order. Their boundaries do not depend on the worker count, so
//! neither do the output bytes. `members` decodes such files in parallel.
use libdeflater::{CompressionLvl, Compressor, Crc};
use std::{
    collections::VecDeque,
    io::{self, Write},
    sync::mpsc::{Receiver, SyncSender, sync_channel},
    thread::JoinHandle,
};

const MEMBER_BYTES: usize = 256 * 1024;
const QUEUED_PER_WORKER: usize = 2;
/// Trimmed reads are read back once or twice, so speed matters more than size.
const LEVEL: i32 = 1;
/// A gzip header whose extra field holds one `FP` entry for the member size.
const HEADER: [u8; 16] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 8, 0, b'F', b'P', 4, 0,
];
const TRAILER_BYTES: usize = 8;

fn encode(compressor: &mut Compressor, block: &[u8]) -> io::Result<Vec<u8>> {
    let body = HEADER.len() + 4;
    let mut member = vec![0; body + compressor.deflate_compress_bound(block.len()) + TRAILER_BYTES];
    let written = compressor
        .deflate_compress(block, &mut member[body..])
        .map_err(|error| io::Error::other(format!("gzip compression failed: {error}")))?;
    let mut crc = Crc::new();
    crc.update(block);
    member.truncate(body + written);
    member.extend_from_slice(&crc.sum().to_le_bytes());
    member.extend_from_slice(&(block.len() as u32).to_le_bytes());
    let size = member.len() as u32;
    member[..HEADER.len()].copy_from_slice(&HEADER);
    member[HEADER.len()..body].copy_from_slice(&size.to_le_bytes());
    Ok(member)
}

fn compressor() -> Compressor {
    Compressor::new(CompressionLvl::new(LEVEL).expect("a libdeflate level"))
}

struct Worker {
    blocks: SyncSender<Vec<u8>>,
    members: Receiver<io::Result<Vec<u8>>>,
    thread: JoinHandle<()>,
}

pub(crate) struct MemberWriter<W> {
    output: W,
    block: Vec<u8>,
    /// Compresses on the calling thread when there are no workers.
    inline: Option<Compressor>,
    workers: Vec<Worker>,
    // Blocks go to the workers in rotation, so these counters give the order.
    pending: VecDeque<usize>,
    next: usize,
    started: bool,
}

impl MemberWriter<()> {
    /// Compression threads for one output of a run with this many threads.
    pub(crate) const fn workers(threads: usize) -> usize {
        if threads / 2 > 4 { 4 } else { threads / 2 }
    }

    /// Match tables, thread stacks and both forms of every queued block.
    pub(crate) const fn memory_bytes(threads: usize) -> u64 {
        let workers = Self::workers(threads);
        let encoders = if workers == 0 { 1 } else { workers };
        (MEMBER_BYTES + encoders * (3 * 1024 * 1024 + (QUEUED_PER_WORKER + 1) * 2 * MEMBER_BYTES))
            as u64
    }
}

impl<W: Write> MemberWriter<W> {
    pub(crate) fn new(output: W, workers: usize) -> io::Result<Self> {
        let inline = (workers == 0).then(compressor);
        let workers = (0..workers)
            .map(|_| {
                let (blocks, queue) = sync_channel::<Vec<u8>>(QUEUED_PER_WORKER);
                let (results, members) = sync_channel(QUEUED_PER_WORKER);
                let thread =
                    std::thread::Builder::new()
                        .name("rnaa-gzip".into())
                        .spawn(move || {
                            let mut compressor = compressor();
                            for block in queue {
                                if results.send(encode(&mut compressor, &block)).is_err() {
                                    break;
                                }
                            }
                        })?;
                Ok(Worker {
                    blocks,
                    members,
                    thread,
                })
            })
            .collect::<io::Result<_>>()?;
        Ok(Self {
            output,
            block: Vec::with_capacity(MEMBER_BYTES),
            inline,
            workers,
            pending: VecDeque::new(),
            next: 0,
            started: false,
        })
    }

    fn write_pending(&mut self) -> io::Result<()> {
        let Some(worker) = self.pending.pop_front() else {
            return Ok(());
        };
        let member = self.workers[worker]
            .members
            .recv()
            .map_err(|_| io::Error::other("gzip compression thread stopped"))??;
        self.output.write_all(&member)
    }

    fn end_member(&mut self) -> io::Result<()> {
        self.started = true;
        if let Some(compressor) = &mut self.inline {
            let member = encode(compressor, &self.block)?;
            self.block.clear();
            return self.output.write_all(&member);
        }
        if self.pending.len() == self.workers.len() * QUEUED_PER_WORKER {
            self.write_pending()?;
        }
        let block = std::mem::replace(&mut self.block, Vec::with_capacity(MEMBER_BYTES));
        self.workers[self.next]
            .blocks
            .send(block)
            .map_err(|_| io::Error::other("gzip compression thread stopped"))?;
        self.pending.push_back(self.next);
        self.next = (self.next + 1) % self.workers.len();
        Ok(())
    }

    /// Write the last member. An empty output is one empty member.
    pub(crate) fn finish(mut self) -> io::Result<()> {
        if !self.block.is_empty() || !self.started {
            self.end_member()?;
        }
        while !self.pending.is_empty() {
            self.write_pending()?;
        }
        self.output.flush()
    }
}

impl<W: Write> Write for MemberWriter<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let count = bytes.len().min(MEMBER_BYTES - self.block.len());
        self.block.extend_from_slice(&bytes[..count]);
        if self.block.len() == MEMBER_BYTES {
            self.end_member()?;
        }
        Ok(count)
    }

    /// Members end only at their fixed size, so buffered bytes stay here.
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl<W> Drop for MemberWriter<W> {
    fn drop(&mut self) {
        for Worker {
            blocks,
            members,
            thread,
        } in self.workers.drain(..)
        {
            drop((blocks, members));
            let _ = thread.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{super::members::MemberDecoder, *};
    use std::io::{BufReader, Read};

    fn reads(bytes: usize) -> Vec<u8> {
        (0..bytes)
            .map(|at| b"@ACGTN+I\n"[(at * 7 + at / 31) % 9])
            .collect()
    }

    #[test]
    fn output_is_sized_members_independent_of_workers_and_write_sizes() -> io::Result<()> {
        for bytes in [0, 1, MEMBER_BYTES - 1, MEMBER_BYTES, 5 * MEMBER_BYTES + 77] {
            let input = reads(bytes);
            let mut expected: Option<Vec<u8>> = None;
            for (workers, chunk) in [(0, 64 * 1024), (1, 977), (3, 700_000)] {
                let mut output = Vec::new();
                let mut writer = MemberWriter::new(&mut output, workers)?;
                for part in input.chunks(chunk) {
                    writer.write_all(part)?;
                }
                writer.finish()?;
                assert_eq!(
                    *expected.get_or_insert_with(|| output.clone()),
                    output,
                    "{bytes} bytes, {workers} workers"
                );
            }
            let encoded = expected.unwrap();
            assert!(super::super::members::starts_sized(&encoded));
            let mut serial = Vec::new();
            flate2::read::MultiGzDecoder::new(encoded.as_slice()).read_to_end(&mut serial)?;
            assert_eq!(serial, input);
            let mut parallel = Vec::new();
            MemberDecoder::new(BufReader::new(encoded.as_slice()))?.read_to_end(&mut parallel)?;
            assert_eq!(parallel, input);
        }
        Ok(())
    }

    #[test]
    fn a_failed_sink_ends_the_writer_and_its_threads() -> io::Result<()> {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("full"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        for workers in [0, 2] {
            let mut writer = MemberWriter::new(Full, workers)?;
            let error = writer
                .write_all(&reads(20 * MEMBER_BYTES))
                .and_then(|()| writer.finish())
                .unwrap_err();
            assert_eq!(error.to_string(), "full");
        }
        Ok(())
    }
}
