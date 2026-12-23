//! Decode size-tagged gzip members on worker threads, in file order.
//!
//! fasterp and BGZF writers emit many small gzip members and record each
//! one's compressed size in its header. The caller's thread reads (and
//! authenticates) the encoded bytes, cuts them into members and hands them to
//! the workers in turn. A file without usable sizes is decoded serially from
//! that point, so the output always equals serial multi-member decoding.
use flate2::read::MultiGzDecoder;
use std::{
    io::{self, BufReader, Chain, Cursor, Read},
    sync::mpsc::{Receiver, SyncSender, sync_channel},
    thread::JoinHandle,
};

const WORKERS: usize = 2;
const QUEUED_PER_WORKER: usize = 2;
/// Larger members are decoded serially, which bounds the buffers held here.
/// fasterp writes 256 KiB of FASTQ per member and BGZF at most 64 KiB.
const MAX_MEMBER_BYTES: usize = 1024 * 1024;
/// Queued members in both forms, the member being read and the one consumed.
pub(super) const BUFFER_BYTES: u64 =
    (2 * (WORKERS * QUEUED_PER_WORKER + 1) * MAX_MEMBER_BYTES) as u64;
pub(super) const THREADS: u64 = WORKERS as u64;

/// Gzip header bytes up to and including XLEN.
const FIXED_HEADER: usize = 12;
const FEXTRA: u8 = 4;

type Serial<R> = MultiGzDecoder<Chain<Cursor<Vec<u8>>, BufReader<R>>>;

enum Source<R> {
    Members(BufReader<R>),
    Serial(Box<Serial<R>>),
}

struct Worker {
    jobs: SyncSender<Vec<u8>>,
    decoded: Receiver<io::Result<Vec<u8>>>,
    thread: JoinHandle<()>,
}

pub(super) struct MemberDecoder<R> {
    source: Option<Source<R>>,
    workers: Vec<Worker>,
    // Members go to the workers in rotation, so these counters give the order.
    sent: usize,
    received: usize,
    finished: bool,
    /// Reported only after the members read before it.
    failure: Option<io::Error>,
    current: Vec<u8>,
    position: usize,
}

/// Compressed member size from fasterp's `FP` or BGZF's `BC` subfield.
fn recorded_size(header: &[u8; FIXED_HEADER], extra: &[u8]) -> Option<usize> {
    if header[..3] != [0x1f, 0x8b, 8] || header[3] & FEXTRA == 0 {
        return None;
    }
    let mut fields = extra;
    while let [a, b, low, high, rest @ ..] = fields {
        let (data, next) = rest.split_at_checked(usize::from(u16::from_le_bytes([*low, *high])))?;
        let size = match ([*a, *b], data) {
            ([b'F', b'P'], &[a, b, c, d]) => Some(u32::from_le_bytes([a, b, c, d]) as usize),
            ([b'B', b'C'], &[a, b]) => Some(usize::from(u16::from_le_bytes([a, b])) + 1),
            _ => None,
        };
        if let Some(size) = size {
            return (size >= FIXED_HEADER + extra.len() + 8).then_some(size);
        }
        fields = next;
    }
    None
}

/// Whether a buffered file prefix starts with a member these workers accept.
pub(super) fn starts_sized(prefix: &[u8]) -> bool {
    let Some((header, rest)) = prefix.split_first_chunk::<FIXED_HEADER>() else {
        return false;
    };
    let extra = usize::from(u16::from_le_bytes([header[10], header[11]]));
    rest.get(..extra)
        .and_then(|extra| recorded_size(header, extra))
        .is_some_and(|size| size <= MAX_MEMBER_BYTES)
}

fn inflate(member: &[u8]) -> io::Result<Vec<u8>> {
    let mut input = member;
    let mut output = Vec::with_capacity(decoded_size(member));
    let mut decoder = flate2::bufread::GzDecoder::new(&mut input);
    // The trailer check has capped the recorded size; do not exceed it.
    (&mut decoder)
        .take(MAX_MEMBER_BYTES as u64 + 1)
        .read_to_end(&mut output)?;
    drop(decoder);
    if output.len() > MAX_MEMBER_BYTES || !input.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "gzip member differs from its recorded size",
        ));
    }
    Ok(output)
}

fn decoded_size(member: &[u8]) -> usize {
    member
        .last_chunk::<4>()
        .map_or(0, |size| u32::from_le_bytes(*size) as usize)
}

impl<R: Read> MemberDecoder<R> {
    pub(super) fn new(input: BufReader<R>) -> io::Result<Self> {
        let workers = (0..WORKERS)
            .map(|_| {
                let (jobs, queue) = sync_channel::<Vec<u8>>(QUEUED_PER_WORKER);
                let (results, decoded) = sync_channel(QUEUED_PER_WORKER);
                let thread = std::thread::Builder::new()
                    .name("rnaa-gunzip".into())
                    .spawn(move || {
                        for member in queue {
                            if results.send(inflate(&member)).is_err() {
                                break;
                            }
                        }
                    })?;
                Ok(Worker {
                    jobs,
                    decoded,
                    thread,
                })
            })
            .collect::<io::Result<_>>()?;
        Ok(Self {
            source: Some(Source::Members(input)),
            workers,
            sent: 0,
            received: 0,
            finished: false,
            failure: None,
            current: Vec::new(),
            position: 0,
        })
    }

    pub(super) fn into_inner(mut self) -> R {
        match self.source.take().expect("open gzip source") {
            Source::Members(input) => input.into_inner(),
            Source::Serial(decoder) => decoder.into_inner().into_inner().1.into_inner(),
        }
    }

    /// Read one member. `None` ends member decoding: at end of input, or after
    /// switching the source to serial decoding.
    fn next_member(&mut self) -> io::Result<Option<Vec<u8>>> {
        let Some(Source::Members(input)) = &mut self.source else {
            return Ok(None);
        };
        let mut member = Vec::new();
        input
            .by_ref()
            .take(FIXED_HEADER as u64)
            .read_to_end(&mut member)?;
        if member.is_empty() {
            return Ok(None);
        }
        let mut size = None;
        if let Ok(header) = <[u8; FIXED_HEADER]>::try_from(member.as_slice())
            && header[3] & FEXTRA != 0
        {
            let extra = u16::from_le_bytes([header[10], header[11]]);
            input
                .by_ref()
                .take(u64::from(extra))
                .read_to_end(&mut member)?;
            size = recorded_size(&header, &member[FIXED_HEADER..])
                .filter(|&size| size <= MAX_MEMBER_BYTES);
        }
        if let Some(size) = size {
            let missing = size - member.len();
            member.reserve_exact(missing);
            let read = input
                .by_ref()
                .take(missing as u64)
                .read_to_end(&mut member)?;
            if read == missing && decoded_size(&member) <= MAX_MEMBER_BYTES {
                return Ok(Some(member));
            }
        }
        // Replay what was read here through the serial decoder.
        let Some(Source::Members(input)) = self.source.take() else {
            unreachable!("members source was matched above")
        };
        self.source = Some(Source::Serial(Box::new(MultiGzDecoder::new(
            Cursor::new(member).chain(input),
        ))));
        Ok(None)
    }

    fn fill_queue(&mut self) {
        while !self.finished && self.sent - self.received < self.workers.len() * QUEUED_PER_WORKER {
            match self.next_member() {
                Ok(Some(member)) => {
                    // A stopped worker is reported when its result is due.
                    let _ = self.workers[self.sent % self.workers.len()]
                        .jobs
                        .send(member);
                    self.sent += 1;
                }
                Ok(None) => self.finished = true,
                Err(error) => {
                    self.failure = Some(error);
                    self.finished = true;
                }
            }
        }
    }
}

impl<R: Read> Read for MemberDecoder<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        loop {
            let ready = &self.current[self.position..];
            if !ready.is_empty() {
                let count = ready.len().min(bytes.len());
                bytes[..count].copy_from_slice(&ready[..count]);
                self.position += count;
                return Ok(count);
            }
            self.fill_queue();
            if self.received < self.sent {
                let worker = &self.workers[self.received % self.workers.len()];
                self.received += 1;
                self.position = 0;
                self.current = Vec::new();
                self.current = worker
                    .decoded
                    .recv()
                    .map_err(|_| io::Error::other("gzip decoding thread stopped"))??;
                continue;
            }
            if let Some(error) = self.failure.take() {
                return Err(error);
            }
            return match &mut self.source {
                Some(Source::Serial(decoder)) => decoder.read(bytes),
                _ => Ok(0),
            };
        }
    }
}

impl<R> Drop for MemberDecoder<R> {
    fn drop(&mut self) {
        for Worker {
            jobs,
            decoded,
            thread,
        } in self.workers.drain(..)
        {
            drop((jobs, decoded));
            let _ = thread.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn member(payload: &[u8], tag: Option<&[u8; 2]>) -> Vec<u8> {
        let build = |extra: Vec<u8>| {
            let mut encoder = flate2::GzBuilder::new();
            if tag.is_some() {
                encoder = encoder.extra(extra);
            }
            let mut encoder = encoder.write(Vec::new(), flate2::Compression::fast());
            encoder.write_all(payload).unwrap();
            encoder.finish().unwrap()
        };
        let extra = |size: usize| match tag {
            Some(b"FP") => [b"FP\x04\x00".as_slice(), &(size as u32).to_le_bytes()].concat(),
            Some(tag) => [
                tag.as_slice(),
                &[2, 0],
                &(size.saturating_sub(1) as u16).to_le_bytes(),
            ]
            .concat(),
            None => Vec::new(),
        };
        let size = build(extra(0)).len();
        build(extra(size))
    }

    fn payload(index: usize, bytes: usize) -> Vec<u8> {
        (0..bytes)
            .map(|at| b"ACGTN\n"[(at * (index + 7) + at / 13) % 6])
            .collect()
    }

    fn decode(bytes: &[u8]) -> io::Result<Vec<u8>> {
        let mut decoder = MemberDecoder::new(BufReader::with_capacity(37, bytes))?;
        let mut output = Vec::new();
        decoder.read_to_end(&mut output)?;
        assert!(decoder.into_inner().is_empty(), "source was not consumed");
        Ok(output)
    }

    #[test]
    fn output_matches_serial_decoding_for_sized_plain_and_mixed_members() {
        type Members = [(usize, Option<&'static [u8; 2]>)];
        let cases: [&Members; 5] = [
            &[(0, Some(b"FP"))],
            &[(9000, Some(b"FP")); 23],
            &[(9000, Some(b"BC")), (0, Some(b"BC")), (1, Some(b"BC"))],
            // The switch to serial decoding must keep the queued members first.
            &[(50_000, Some(b"FP")), (70, None), (9000, Some(b"FP"))],
            // Too large to buffer.
            &[
                (10, Some(b"FP")),
                (3 * MAX_MEMBER_BYTES, Some(b"FP")),
                (10, Some(b"FP")),
            ],
        ];
        for case in cases {
            let mut encoded = Vec::new();
            let mut expected = Vec::new();
            for (index, &(bytes, tag)) in case.iter().enumerate() {
                let payload = payload(index, bytes);
                encoded.extend(member(&payload, tag));
                expected.extend(payload);
            }
            assert!(starts_sized(&encoded));
            assert!(decode(&encoded).unwrap() == expected);
        }
        assert!(!starts_sized(&member(b"ACGT", None)));
        assert!(!starts_sized(&member(b"ACGT", Some(b"FP"))[..13]));
    }

    #[test]
    fn damaged_members_fail_after_the_bytes_before_them() {
        let good = member(&payload(0, 5000), Some(b"FP"));
        let mut checksum = good.clone();
        let at = checksum.len() - 6;
        checksum[at] ^= 1;
        for damaged in [
            checksum,
            good[..good.len() - 3].to_vec(),
            good[..7].to_vec(),
            b"not gzip at all".to_vec(),
        ] {
            let mut decoder =
                MemberDecoder::new(BufReader::new(Cursor::new([&good[..], &damaged].concat())))
                    .unwrap();
            let mut output = Vec::new();
            let error = decoder.read_to_end(&mut output).unwrap_err();
            assert!(matches!(
                error.kind(),
                io::ErrorKind::InvalidData
                    | io::ErrorKind::InvalidInput
                    | io::ErrorKind::UnexpectedEof
            ));
            assert!(output.starts_with(&payload(0, 5000)));
        }
    }

    #[test]
    fn dropping_a_partly_read_stream_stops_its_workers() {
        let encoded = member(&payload(1, 9000), Some(b"FP")).repeat(40);
        let mut decoder = MemberDecoder::new(BufReader::new(&encoded[..])).unwrap();
        decoder.read_exact(&mut [0; 10]).unwrap();
        drop(decoder);
    }
}
