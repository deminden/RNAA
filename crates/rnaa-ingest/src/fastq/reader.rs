use super::{
    FastqLimits, FastqSummary,
    members::{self, MemberDecoder},
};
use crate::bounded_line::{read_line_admitted, visit_line};
use anyhow::{Context, Result, anyhow};
use flate2::read::MultiGzDecoder;
use rnaa_runtime::Fence;
use rnaa_runtime::metrics::{self, Counted, Counter};
use rnaa_storage::error::{Condition, io_error, tag};
use sha2::{Digest, Sha256};
use std::{
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

pub(super) const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Inspect a FASTQ file's codec for sizing. The decoder authenticates the
/// complete encoded bytes and enforces the resulting line limit while decoding.
pub(crate) fn probe_decoded_lane_bytes(path: &Path, bytes: u64, fence: &Fence<'_>) -> Result<u64> {
    fence.poll()?;
    let mut input = rnaa_storage::filesystem::open_read_only(path)?;
    let metadata = input.metadata()?;
    if !metadata.is_file() || metadata.len() != bytes {
        return Err(Condition::InputChanged.with_message(format_args!(
            "FASTQ changed before sizing: {}",
            path.display()
        )));
    }
    let mut prefix = [0; 2];
    input.read_exact(&mut prefix[..bytes.min(2) as usize])?;
    Ok(if prefix == GZIP_MAGIC {
        // A Deflate length/distance pair emits at most 258 bytes from at least two bits.
        bytes.saturating_mul(1032)
    } else {
        bytes
    })
}

/// Read a complete FASTQ file, checking its records and its recorded digest.
/// Each visited line ends with a line feed.
pub(crate) fn visit_records(
    file: &rnaa_storage::ManifestArtifact,
    limits: FastqLimits,
    fence: &Fence<'_>,
    mut visit: impl FnMut([&[u8]; 4]) -> Result<()>,
) -> Result<FastqSummary> {
    let mut input = Decoded::open(file.reader_checked(fence)?, false)?;
    let mut summary = FastqSummary::default();
    let mut record = Record::default();
    loop {
        fence.check()?;
        if let Some(plain) = PlainRecord::get(input.fill_buf()?) {
            plain.observe(limits, &mut summary)?;
            visit(plain.lines)?;
            let bytes = plain.bytes;
            input.consume(bytes);
        } else if record.read(&mut input, limits, &mut summary, fence, None, |_, _| Ok(()))? {
            visit(record.lines.each_ref().map(Vec::as_slice))?;
        } else {
            break;
        }
        summary.fragments += 1;
    }
    input.into_inner().finish_witness()?;
    Ok(summary)
}

type Gzip<R> = BufReader<Counted<GzipPayload<R>>>;

pub(super) enum GzipPayload<R> {
    Serial(Box<MultiGzDecoder<BufReader<R>>>),
    Members(Box<MemberDecoder<R>>),
}

impl<R: Read> Read for GzipPayload<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Serial(input) => input.read(bytes),
            Self::Members(input) => input.read(bytes),
        }
        .map_err(|error| {
            let kind = error.kind();
            if error.raw_os_error().is_none()
                && matches!(
                    kind,
                    io::ErrorKind::InvalidData
                        | io::ErrorKind::InvalidInput
                        | io::ErrorKind::UnexpectedEof
                )
            {
                io_error(kind, tag(error.into(), Condition::InvalidInput))
            } else {
                error
            }
        })
    }
}

pub(super) enum Decoded<R> {
    Plain(BufReader<R>),
    Gzip(Box<Gzip<R>>),
}

impl<R: Read> Decoded<R> {
    /// With `parallel`, gzip members that record their size decode on threads.
    pub(super) fn open(input: R, parallel: bool) -> Result<Self> {
        let mut input = BufReader::new(input);
        metrics::inc(Counter::FastqDecodePasses);
        let prefix = input.fill_buf()?;
        if prefix.starts_with(&GZIP_MAGIC) {
            let payload = if parallel && members::starts_sized(prefix) {
                GzipPayload::Members(Box::new(MemberDecoder::new(input)?))
            } else {
                GzipPayload::Serial(Box::new(MultiGzDecoder::new(input)))
            };
            Ok(Self::Gzip(Box::new(BufReader::new(Counted::new(
                payload,
                Counter::GzipBytesDecompressed,
            )))))
        } else {
            Ok(Self::Plain(input))
        }
    }

    pub(super) fn into_inner(self) -> R {
        match self {
            Self::Plain(input) => input.into_inner(),
            Self::Gzip(input) => match input.into_inner().into_inner() {
                GzipPayload::Serial(input) => input.into_inner().into_inner(),
                GzipPayload::Members(input) => input.into_inner(),
            },
        }
    }
}

impl<R: Read> Read for Decoded<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Plain(input) => input.read(bytes),
            Self::Gzip(input) => input.read(bytes),
        }
    }
}

impl<R: Read> BufRead for Decoded<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Plain(input) => input.fill_buf(),
            Self::Gzip(input) => input.fill_buf(),
        }
    }

    fn consume(&mut self, bytes: usize) {
        match self {
            Self::Plain(input) => input.consume(bytes),
            Self::Gzip(input) => input.consume(bytes),
        }
    }
}
#[derive(Default)]
pub(super) struct Record {
    pub lines: [Vec<u8>; 4],
    pub wire_bytes: u64,
    pub normalized_bytes: u64,
    pub scratch_bytes: u64,
    pub sequence_bytes: usize,
    pub elide_metadata: bool,
}
impl Record {
    /// Validation checks the identifier directly in a complete buffered
    /// record. Refill-spanning records use the normal line reader.
    pub(super) fn inspect(
        &mut self,
        input: &mut dyn BufRead,
        limits: FastqLimits,
        summary: &mut FastqSummary,
        fence: &Fence<'_>,
        mut header: impl FnMut(&[u8]),
    ) -> Result<bool> {
        fence.check()?;
        let buffer = match input.fill_buf() {
            Ok(buffer) => buffer,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => &[],
            Err(error) => return Err(error.into()),
        };
        let Some(record) = PlainRecord::get(buffer) else {
            let read = self.read(input, limits, summary, fence, None, |_, _| Ok(()))?;
            if read {
                header(&self.lines[0]);
                if summary.paired {
                    let header = &mut self.lines[0];
                    header.truncate(read_id(header).len());
                }
            }
            return Ok(read);
        };
        if let Some(limit) = limits.max_decoded_bytes
            && record.bytes as u64 > limit.saturating_sub(summary.decoded_bytes)
        {
            return Err(super::decoded_limit_exceeded(limit));
        }
        record.observe(limits, summary)?;
        header(record.lines[0]);
        if summary.paired {
            self.lines[0].clear();
            self.lines[0].extend_from_slice(read_id(record.lines[0]));
        }
        let bytes = record.bytes;
        input.consume(bytes);
        Ok(true)
    }

    pub(super) fn read(
        &mut self,
        reader: &mut dyn BufRead,
        limits: FastqLimits,
        summary: &mut FastqSummary,
        fence: &Fence<'_>,
        mut pairing: Option<&mut Sha256>,
        mut admit: impl FnMut(u64, &FastqSummary) -> Result<()>,
    ) -> Result<bool> {
        fence.check()?;
        let lines = &mut self.lines;
        let mut wire = 0_u64;
        let mut normalized = 0_u64;
        let mut scratch = 0_u64;
        let mut maximum = 0;
        for (index, line) in lines.iter_mut().enumerate() {
            line.clear();
            let decoded_remaining = limits
                .max_decoded_bytes
                .map(|limit| limit.saturating_sub(summary.decoded_bytes));
            let allowed = (limits.max_line_bytes as u64).min(decoded_remaining.unwrap_or(u64::MAX));
            let mut check = |length: usize, stored: usize| {
                if decoded_remaining.is_some_and(|remaining| length as u64 > remaining) {
                    return Err(super::decoded_limit_exceeded(
                        limits.max_decoded_bytes.unwrap(),
                    ));
                }
                limits.check_line_length(length)?;
                admit(scratch.saturating_add(stored as u64), summary)
            };
            let metadata = self.elide_metadata && matches!(index, 0 | 2);
            let (read, line_bytes) = if metadata {
                read_metadata(
                    reader,
                    allowed + 1,
                    line,
                    pairing.as_deref_mut().filter(|_| index == 0),
                    fence,
                    check,
                )?
            } else {
                let read = read_line_admitted(reader, allowed + 1, line, fence, |length| {
                    check(length, length)
                })?;
                (
                    read,
                    normalized_length(
                        read,
                        line.ends_with(b"\n"),
                        line.ends_with(b"\r") || line.ends_with(b"\r\n"),
                    ),
                )
            };
            if read == 0 {
                if index == 0 {
                    return Ok(false);
                }
                return Err(tag(
                    anyhow!("truncated FASTQ record"),
                    Condition::InvalidInput,
                ));
            }
            summary.add_decoded_bytes(read as u64)?;
            wire += read as u64;
            normalized += line_bytes;
            scratch += if metadata { line.len() } else { read } as u64;
            maximum = maximum.max(read);
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            line.push(b'\n');
        }
        let lines = lines.each_ref().map(Vec::as_slice);
        observe(lines, wire, maximum, summary)?;
        if !self.elide_metadata
            && let Some(pairing) = pairing
        {
            hash_read_id(pairing, lines[0]);
        }
        self.wire_bytes = wire;
        self.normalized_bytes = normalized;
        self.scratch_bytes = scratch;
        self.sequence_bytes = lines[1].len() - 1;
        Ok(true)
    }
}

fn normalized_length(read: usize, lf: bool, cr: bool) -> u64 {
    read as u64 + 1 - u64::from(lf) - u64::from(cr)
}

/// Retain the header token needed for lane matching and the required marker
/// on each metadata line. Validate the entire original line before handoff.
fn read_metadata(
    reader: &mut dyn BufRead,
    remaining: u64,
    token: &mut Vec<u8>,
    pairing: Option<&mut Sha256>,
    fence: &Fence<'_>,
    mut check: impl FnMut(usize, usize) -> Result<()>,
) -> Result<(usize, u64)> {
    let mut identifier = pairing.map(Identifier::new);
    let mut tail = [0; 2];
    let mut utf8 = Utf8Tail::default();
    let read = visit_line(reader, remaining, fence, |chunk, length| {
        check(length, 1)?;
        utf8.validate(chunk)?;
        if let Some(id) = &mut identifier {
            id.push(chunk);
        }
        if length == chunk.len() {
            token.push(chunk[0]);
        }
        tail = match chunk {
            [last] => [tail[1], *last],
            [.., prior, last] => [*prior, *last],
            [] => unreachable!("line visitor supplies a nonempty chunk"),
        };
        Ok(())
    })?;
    if utf8.used != 0 {
        return Err(invalid_metadata());
    }
    if read != 0
        && let Some(id) = identifier
    {
        id.finish();
    }
    let lf = tail[1] == b'\n';
    let cr = tail[usize::from(!lf)] == b'\r';
    Ok((read, normalized_length(read, lf, cr)))
}

/// Only the last two identifier bytes can be a mate suffix.
struct Identifier<'a> {
    pairing: &'a mut Sha256,
    tail: [u8; 2],
    used: usize,
    ended: bool,
}

impl<'a> Identifier<'a> {
    fn new(pairing: &'a mut Sha256) -> Self {
        Self {
            pairing,
            tail: [0; 2],
            used: 0,
            ended: false,
        }
    }

    fn push(&mut self, chunk: &[u8]) {
        if self.ended {
            return;
        }
        let length = chunk
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(chunk.len());
        self.ended = length != chunk.len();
        let bytes = &chunk[..length];
        if bytes.len() >= 2 {
            self.pairing.update(&self.tail[..self.used]);
            let (prefix, suffix) = bytes.split_at(bytes.len() - 2);
            self.pairing.update(prefix);
            self.tail.copy_from_slice(suffix);
            self.used = 2;
        } else if let [byte] = bytes {
            if self.used == 2 {
                self.pairing.update(&self.tail[..1]);
                self.tail[0] = self.tail[1];
                self.tail[1] = *byte;
            } else {
                self.tail[self.used] = *byte;
                self.used += 1;
            }
        }
    }

    fn finish(self) {
        self.pairing
            .update(without_mate_suffix(&self.tail[..self.used]));
        self.pairing.update(b"\n");
    }
}

#[derive(Default)]
struct Utf8Tail {
    bytes: [u8; 4],
    used: usize,
}

impl Utf8Tail {
    fn validate(&mut self, mut input: &[u8]) -> Result<()> {
        if self.used != 0 {
            let width = self.bytes[0].leading_ones() as usize;
            let copy = input.len().min(width - self.used);
            self.bytes[self.used..self.used + copy].copy_from_slice(&input[..copy]);
            self.used += copy;
            if self.used < width {
                return Ok(());
            }
            std::str::from_utf8(&self.bytes[..width]).map_err(|_| invalid_metadata())?;
            self.used = 0;
            input = &input[copy..];
        }
        match std::str::from_utf8(input) {
            Ok(_) => Ok(()),
            Err(error) if error.error_len().is_none() => {
                let tail = &input[error.valid_up_to()..];
                self.used = tail.len();
                self.bytes[..self.used].copy_from_slice(tail);
                Ok(())
            }
            Err(_) => Err(invalid_metadata()),
        }
    }
}

fn invalid_metadata() -> anyhow::Error {
    Condition::InvalidInput.with_message("FASTQ record is not UTF-8")
}

pub(super) struct PlainRecord<'a> {
    pub lines: [&'a [u8]; 4],
    pub bytes: usize,
}

impl<'a> PlainRecord<'a> {
    /// Borrow all four lines of a complete LF-terminated record.
    pub(super) fn get(mut bytes: &'a [u8]) -> Option<Self> {
        let start = bytes.len();
        let mut lines = [&[][..]; 4];
        for line in &mut lines {
            let end = memchr::memchr(b'\n', bytes)?;
            if end > 0 && bytes[end - 1] == b'\r' {
                return None;
            }
            (*line, bytes) = bytes.split_at(end + 1);
        }
        Some(Self {
            lines,
            bytes: start - bytes.len(),
        })
    }

    pub(super) fn observe(&self, limits: FastqLimits, summary: &mut FastqSummary) -> Result<()> {
        let maximum = self.lines.iter().map(|line| line.len()).max().unwrap();
        limits.check_line_length(maximum)?;
        observe(self.lines, self.bytes as u64, maximum, summary)?;
        summary.add_decoded_bytes(self.bytes as u64)
    }
}

fn observe(lines: [&[u8]; 4], wire: u64, maximum: usize, summary: &mut FastqSummary) -> Result<()> {
    let seq = &lines[1][..lines[1].len() - 1];
    let quality = &lines[3][..lines[3].len() - 1];
    if !lines[0].starts_with(b"@")
        || !lines[2].starts_with(b"+")
        || !super::valid_bases_and_quality(seq, quality)
    {
        return Err(tag(
            anyhow!("malformed FASTQ record"),
            Condition::InvalidInput,
        ));
    }
    // Headers and plus lines keep the public UTF-8 input contract.
    for line in [lines[0], lines[2]] {
        std::str::from_utf8(line)
            .context("FASTQ record is not UTF-8")
            .map_err(|error| tag(error, Condition::InvalidInput))?;
    }
    summary.total_sequence_bytes += seq.len() as u64;
    summary.max_sequence_bytes = summary.max_sequence_bytes.max(seq.len());
    summary.min_sequence_bytes = if summary.min_sequence_bytes == 0 {
        seq.len()
    } else {
        summary.min_sequence_bytes.min(seq.len())
    };
    summary.max_record_bytes = summary.max_record_bytes.max(wire);
    summary.max_line_bytes = summary.max_line_bytes.max(maximum);
    summary.min_record_bytes = summary.min_record_bytes.min(wire);
    Ok(())
}

pub(super) fn read_id(header: &[u8]) -> &[u8] {
    let id = header
        .split(|byte| byte.is_ascii_whitespace())
        .next()
        .unwrap_or_default();
    without_mate_suffix(id)
}

fn without_mate_suffix(id: &[u8]) -> &[u8] {
    id.strip_suffix(b"/1")
        .or_else(|| id.strip_suffix(b"/2"))
        .unwrap_or(id)
}

pub(super) fn hash_read_id(pairing: &mut Sha256, header: &[u8]) {
    pairing.update(read_id(header));
    pairing.update(b"\n");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bounded_line::read_line;
    use rnaa_storage::error::condition;
    use std::{
        io::{Cursor, Read},
        sync::atomic::{AtomicBool, Ordering::Relaxed},
        time::Duration,
    };

    #[test]
    fn streamed_mate_ids_keep_exact_token_bytes_across_refills() -> Result<()> {
        for (header, framed) in [
            ("@id/1\r\n", "@id\n"),
            ("@id/2 comment\n", "@id\n"),
            ("@id suffix/1\tcomment\n", "@id suffix\n"),
            ("@id/12\n", "@id/12\n"),
        ] {
            for width in [1, 2, 3, 7] {
                let mut input = BufReader::with_capacity(width, header.as_bytes());
                let mut pairing = Sha256::new();
                let mut token = Vec::new();
                read_metadata(
                    &mut input,
                    64,
                    &mut token,
                    Some(&mut pairing),
                    &Fence::never(),
                    |_, retained| {
                        assert_eq!(retained, 1);
                        Ok(())
                    },
                )?;
                assert_eq!(pairing.finalize(), Sha256::digest(framed));
                assert_eq!(token, b"@");
            }
        }
        Ok(())
    }

    #[test]
    fn elided_metadata_rejects_invalid_utf8_across_input_chunks() -> Result<()> {
        for line in [
            b"+ note \xf0\x9f\x8c\x8d\r\n".as_slice(),
            b"+ note \xf0\x9f\xff\x8d\r\n",
        ] {
            for width in [1, 2, 3, 7, 8192] {
                let mut input = BufReader::with_capacity(width, line);
                let mut token = Vec::new();
                let result = read_metadata(
                    &mut input,
                    64,
                    &mut token,
                    None,
                    &Fence::never(),
                    |_, stored| {
                        assert_eq!(stored, 1);
                        Ok(())
                    },
                );
                if std::str::from_utf8(line).is_ok() {
                    assert_eq!(result?, (line.len(), line.len() as u64 - 1));
                    assert_eq!(token, b"+");
                } else {
                    assert_eq!(
                        condition(&result.unwrap_err()),
                        Some(Condition::InvalidInput)
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cancellation_interrupts_one_long_fastq_line() {
        struct CancelPartway<'a> {
            bytes: Cursor<Vec<u8>>,
            cancelled: &'a AtomicBool,
        }
        impl Read for CancelPartway<'_> {
            fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
                let count = self.bytes.read(buffer)?;
                if self.bytes.position() >= 64 * 1024 {
                    self.cancelled.store(true, Relaxed);
                }
                Ok(count)
            }
        }
        let cancelled = AtomicBool::new(false);
        let mut input = BufReader::new(CancelPartway {
            bytes: Cursor::new(vec![b'A'; 1024 * 1024]),
            cancelled: &cancelled,
        });
        let probe = || {
            if cancelled.load(Relaxed) {
                return Err(tag(
                    anyhow!("cancelled in long FASTQ line"),
                    Condition::Cancelled,
                ));
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let mut line = Vec::new();
        let error = read_line(&mut input, 1024 * 1024, &mut line, &fence).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(line.len() <= 64 * 1024);
    }
}
