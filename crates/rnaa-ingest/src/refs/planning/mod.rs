//! Bounded decoded-source observations and structural build/publication promises.
mod resources;
#[cfg(test)]
mod tests;
mod unique;
use super::annotation::scan_rows;
use crate::bounded_line::read_line;
use anyhow::{Context, Result};
use flate2::bufread::{GzDecoder, MultiGzDecoder};
use rnaa_storage::{
    Fence, ManifestArtifact,
    config::RefsConfig,
    error::{Condition, tag},
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::{Path, PathBuf},
};
use unique::UniqueWords;
const MIB: u64 = 1024 * 1024;

#[derive(Clone, Copy)]
pub(super) struct Limits {
    pub line: usize,
    pub decoded: Option<u64>,
}
impl TryFrom<&RefsConfig> for Limits {
    type Error = anyhow::Error;
    fn try_from(config: &RefsConfig) -> Result<Self> {
        config.validate()?;
        Ok(Self {
            line: usize::try_from(config.max_source_line_mb * MIB)?,
            decoded: if config.max_decoded_mb == 0 {
                None
            } else {
                Some(config.max_decoded_mb * MIB)
            },
        })
    }
}
fn open_decoded<'a>(source: impl Read + 'a) -> Result<Box<dyn BufRead + 'a>> {
    let mut source = BufReader::new(source);
    Ok(if source.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Box::new(BufReader::new(MultiGzDecoder::new(source)))
    } else {
        Box::new(source)
    })
}

/// The builder accepts a path and reads it sequentially. Probe reopening the
/// reader because `/dev/fd` may be unavailable in a restricted environment.
pub(super) fn fasta_pipe() -> io::Result<(io::PipeReader, io::PipeWriter, PathBuf)> {
    #[cfg(unix)]
    {
        use std::os::fd::AsRawFd;
        let (reader, writer) = io::pipe()?;
        let path = PathBuf::from(format!("/dev/fd/{}", reader.as_raw_fd()));
        File::open(&path)?;
        Ok((reader, writer, path))
    }
    #[cfg(not(unix))]
    Err(io::Error::from(io::ErrorKind::Unsupported))
}

/// Detect a second gzip member during the bounded FASTA scan. The pinned
/// native index builder can decode a single member from its original path.
enum FastaInput<R: BufRead> {
    Plain(R),
    Single(Option<GzDecoder<R>>),
    Multiple(MultiGzDecoder<R>),
}

impl<R: BufRead> FastaInput<R> {
    fn open(mut source: R) -> Result<Self> {
        Ok(if source.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
            Self::Single(Some(GzDecoder::new(source)))
        } else {
            Self::Plain(source)
        })
    }
}

impl<R: BufRead> Read for FastaInput<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        match self {
            Self::Plain(source) => source.read(buffer),
            Self::Multiple(source) => source.read(buffer),
            Self::Single(first) => {
                let Some(decoder) = first.as_mut() else {
                    return Ok(0);
                };
                let n = decoder.read(buffer)?;
                if n > 0 {
                    return Ok(n);
                }
                let mut source = first.take().expect("open gzip member").into_inner();
                if source.fill_buf()?.is_empty() {
                    return Ok(0);
                }
                *self = Self::Multiple(MultiGzDecoder::new(source));
                self.read(buffer)
            }
        }
    }
}

pub(super) struct Lines<'a> {
    reader: Box<dyn BufRead + 'a>,
    pub bytes: u64,
    pub rows: u64,
    pub max_line: usize,
    limits: Limits,
    limit_condition: Condition,
    hash: Sha256,
    fence: &'a Fence<'a>,
}
impl<'a> Lines<'a> {
    pub fn from_planned_gtf(path: &Path, plan: &GtfPlan, fence: &'a Fence<'a>) -> Result<Self> {
        let mut lines = Self::from_reader(
            File::open(path)?,
            Limits {
                line: plan.max_line,
                decoded: Some(plan.decoded_bytes),
            },
            fence,
        )?;
        lines.limit_condition = Condition::InputChanged;
        Ok(lines)
    }

    fn from_reader(source: impl Read + 'a, limits: Limits, fence: &'a Fence<'a>) -> Result<Self> {
        Self::from_decoded(open_decoded(source)?, limits, fence)
    }

    fn from_decoded(
        reader: Box<dyn BufRead + 'a>,
        limits: Limits,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        fence.poll()?;
        Ok(Self {
            reader,
            bytes: 0,
            rows: 0,
            max_line: 0,
            limits,
            limit_condition: Condition::ResourceRefused,
            hash: Sha256::new(),
            fence,
        })
    }
    pub fn next(&mut self, line: &mut Vec<u8>) -> Result<bool> {
        self.fence.check()?;
        line.clear();
        let allowed = (self.limits.line as u64).min(
            self.limits
                .decoded
                .map_or(u64::MAX, |n| n.saturating_sub(self.bytes)),
        );
        let count = read_line(&mut *self.reader, allowed + 1, line, self.fence)?;
        if count == 0 {
            return Ok(false);
        }
        self.bytes = self
            .bytes
            .checked_add(count as u64)
            .context("reference decoded byte count overflows")?;
        if count > self.limits.line || self.limits.decoded.is_some_and(|n| self.bytes > n) {
            return Err(self
                .limit_condition
                .with_message("reference source exceeds its decoded line/group byte limit"));
        }
        self.rows = self
            .rows
            .checked_add(1)
            .context("reference row counter overflows")?;
        self.max_line = self.max_line.max(count);
        self.hash.update(&*line);
        Ok(true)
    }
    pub fn digest(&self) -> String {
        hex::encode(self.hash.clone().finalize())
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub(super) struct FastaPlan {
    pub decoded_bytes: u64,
    pub decoded_sha256: String,
    pub max_line: usize,
    pub transcripts: u64,
    pub bases: u64,
    pub max_sequence: u64,
    pub name_bytes: u64,
    pub kmer_positions: u64,
    pub clean_unique_kmers: u64,
    pub uncertain_kmers: u64,
    pub unique_kmers_upper: u64,
}
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub(super) struct GtfPlan {
    pub decoded_bytes: u64,
    pub decoded_sha256: String,
    pub max_line: usize,
    pub rows: u64,
    pub string_bytes: u64,
}
#[derive(Clone, Debug, serde::Serialize)]
pub(super) struct Plan {
    pub model: &'static str,
    pub fasta: FastaPlan,
    pub gtf: GtfPlan,
    pub memory_bytes: u64,
    pub copy_bytes: u64,
    pub staging_bytes: u64,
    pub stream_fasta: bool,
    pub index_bytes: u64,
    pub table_bytes: u64,
    pub metadata_bytes: u64,
    pub threads: usize,
}
fn add(value: &mut u64, n: u64) -> Result<()> {
    *value = value
        .checked_add(n)
        .context("reference observation overflows")?;
    Ok(())
}
#[derive(Clone, Copy)]
pub(super) struct SourceCopy<'a> {
    pub input: &'a ManifestArtifact,
    pub path: &'a Path,
}

impl SourceCopy<'_> {
    pub fn witness(self) -> ManifestArtifact {
        self.input.at_path(self.path)
    }

    fn disk_remaining(self) -> Option<DiskRequest> {
        let written = self.path.metadata().map_or(0, |metadata| metadata.len());
        let bytes = self.input.bytes.saturating_sub(written);
        (bytes > 0).then(|| DiskRequest::new(self.path, bytes))
    }

    pub fn parse<T>(
        self,
        fence: &Fence<'_>,
        parse: impl FnOnce(&mut dyn Read) -> Result<T>,
    ) -> Result<T> {
        let mut input = self.input.reader_checked(fence)?;
        let mut output = File::create_new(self.path)?;
        let result = parse(&mut rnaa_runtime::CopyingReader {
            input: &mut input,
            output: &mut output,
        });
        if result.is_err() {
            fence.check_now()?;
            self.input.require_current(
                fence,
                format_args!(
                    "reference source changed before copying: {}",
                    self.input.path
                ),
            )?;
        }
        let result = result?;
        input.finish()?;
        Ok(result)
    }
}

fn scan_fasta(
    source: &mut dyn Read,
    limits: Limits,
    k: usize,
    words: &mut UniqueWords<'_>,
    fence: &Fence<'_>,
) -> Result<(FastaPlan, bool)> {
    let mut decoded = FastaInput::open(BufReader::new(source))?;
    let mut reader = Lines::from_decoded(Box::new(BufReader::new(&mut decoded)), limits, fence)?;
    let mut line = Vec::new();
    let mut plan = FastaPlan::default();
    let (mut length, mut clean, mut fwd, mut rev) = (0_u64, 0_usize, 0_u64, 0_u64);
    let mask = (1_u64 << (2 * k)) - 1;
    while reader.next(&mut line)? {
        let text = source_text(&line, Condition::InvalidInput)?;
        if let Some(name) = text.strip_prefix('>') {
            plan.max_sequence = plan.max_sequence.max(length);
            length = 0;
            clean = 0;
            fwd = 0;
            rev = 0;
            add(&mut plan.transcripts, 1)?;
            let name = name.split_whitespace().next().unwrap_or("");
            add(
                &mut plan.name_bytes,
                if name.is_empty() {
                    20
                } else {
                    name.len() as u64
                },
            )?;
        } else {
            if plan.transcripts == 0 && !text.is_empty() {
                return Err(Condition::InvalidInput
                    .with_message("reference FASTA sequence precedes its first header"));
            }
            if !text.is_ascii() {
                return Err(Condition::InvalidInput
                    .with_message("reference FASTA sequence must contain ASCII symbols"));
            }
            for frame in text.as_bytes().chunks(64 * 1024) {
                if text.len() >= 64 * 1024 {
                    fence.poll()?;
                }
                for &byte in frame {
                    length = length
                        .checked_add(1)
                        .context("reference sequence length overflows")?;
                    add(&mut plan.bases, 1)?;
                    let code = match byte.to_ascii_uppercase() {
                        b'A' => Some(0),
                        b'C' => Some(1),
                        b'G' => Some(2),
                        b'T' | b'U' => Some(3),
                        _ => None,
                    };
                    if let Some(code) = code {
                        fwd = ((fwd << 2) | code) & mask;
                        rev = (rev >> 2) | ((3 - code) << (2 * (k - 1)));
                        clean = clean.saturating_add(1);
                    } else {
                        clean = 0;
                        fwd = 0;
                        rev = 0;
                    }
                    if length >= k as u64 {
                        add(&mut plan.kmer_positions, 1)?;
                        if clean >= k {
                            words.push(fwd.min(rev))?;
                        } else {
                            add(&mut plan.uncertain_kmers, 1)?;
                        }
                    }
                }
            }
            if length > i32::MAX as u64 {
                return Err(Condition::ResourceRefused
                    .with_message("reference transcript exceeds the engine's positional width"));
            }
        }
    }
    plan.max_sequence = plan.max_sequence.max(length);
    if plan.transcripts == 0 || plan.bases == 0 {
        return Err(Condition::InvalidInput
            .with_message("reference FASTA has no usable transcript collection"));
    }
    if plan.transcripts > i32::MAX as u64 {
        return Err(Condition::ResourceRefused
            .with_message("reference transcript count exceeds the engine's width"));
    }
    plan.decoded_bytes = reader.bytes;
    plan.max_line = reader.max_line;
    plan.decoded_sha256 = reader.digest();
    drop(reader);
    let multiple_members = matches!(decoded, FastaInput::Multiple(_));
    Ok((plan, multiple_members))
}
pub(super) fn scan_gtf(
    source: &mut dyn Read,
    limits: Limits,
    fence: &Fence<'_>,
) -> Result<GtfPlan> {
    scan_rows(
        Lines::from_reader(source, limits, fence)?,
        None,
        |_, _, _| Ok(()),
    )
}

pub(super) fn source_text(line: &[u8], condition: Condition) -> Result<&str> {
    Ok(std::str::from_utf8(line)
        .context("reference source is not UTF-8")
        .map_err(|error| tag(error, condition))?
        .trim_end_matches(['\n', '\r']))
}
