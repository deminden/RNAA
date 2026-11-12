//! All biological records are required; no spot/segment sampling or orphan loss.
use anyhow::{Context, Result, bail};
use rnaa_core::LibraryLayout;

pub(super) struct Decoder {
    run: String,
    paired: bool,
    total: u64,
    records: u64,
    max_line: usize,
    line: Vec<u8>,
    record: Vec<Vec<u8>>,
    segments: [Option<u64>; 2],
}
impl Decoder {
    pub fn new(run: &str, layout: LibraryLayout, total: u64, max_line: usize) -> Result<Self> {
        if total == 0 || max_line == 0 {
            bail!("archive has no spots or invalid line allowance");
        }
        let paired = match layout {
            LibraryLayout::Single => false,
            LibraryLayout::Paired => true,
            LibraryLayout::Unknown => {
                bail!("SRA extraction requires a declared single/paired layout")
            }
        };
        total
            .checked_mul(if paired { 2 } else { 1 })
            .context("archive record count overflows")?;
        Ok(Self {
            run: run.into(),
            paired,
            total,
            records: 0,
            max_line,
            line: Vec::new(),
            record: Vec::new(),
            segments: [None, None],
        })
    }
    pub fn feed(
        &mut self,
        mut bytes: &[u8],
        write: &mut impl FnMut(usize, &[u8]) -> Result<()>,
    ) -> Result<()> {
        while !bytes.is_empty() {
            let n = bytes
                .iter()
                .position(|b| *b == b'\n')
                .map_or(bytes.len(), |n| n + 1);
            if self
                .line
                .len()
                .checked_add(n)
                .is_none_or(|n| n > self.max_line)
            {
                bail!("xsra FASTQ line exceeds its byte allowance");
            }
            self.line.extend_from_slice(&bytes[..n]);
            bytes = &bytes[n..];
            if self.line.last() != Some(&b'\n') {
                continue;
            }
            self.line.pop();
            if self.line.last() == Some(&b'\r') {
                self.line.pop();
            }
            self.record.push(std::mem::take(&mut self.line));
            if self.record.len() == 4 {
                self.emit(write)?;
                self.record.clear();
            }
        }
        Ok(())
    }
    fn emit(&mut self, write: &mut impl FnMut(usize, &[u8]) -> Result<()>) -> Result<()> {
        let (head, seq, plus, qual) = (
            &self.record[0],
            &self.record[1],
            &self.record[2],
            &self.record[3],
        );
        if seq.is_empty()
            || !seq.is_ascii()
            || seq.len() != qual.len()
            || qual.iter().any(|b| !(33..=126).contains(b))
            || plus != b"+"
        {
            bail!("xsra emitted malformed FASTQ or unsupported/missing Phred+33 qualities");
        }
        let header = std::str::from_utf8(head).context("xsra header is not UTF-8")?;
        let (prefix, sid) = header.rsplit_once('.').context("xsra segment ID missing")?;
        let (prefix, rid) = prefix.rsplit_once('.').context("xsra spot ID missing")?;
        if prefix != "@archive" {
            bail!("unexpected xsra header format");
        }
        let sid: u64 = sid.parse().context("invalid xsra segment ID")?;
        let rid: u64 = rid.parse().context("invalid xsra spot ID")?;
        let width = if self.paired { 2 } else { 1 };
        let expected = self.records / width + 1;
        let role = (self.records % width) as usize;
        if rid != expected || rid > self.total {
            bail!(
                "xsra output has missing, duplicate, reordered or extra biological spots; expected {expected}, got {rid}"
            );
        }
        if self.segments[role].is_some_and(|s| s != sid) {
            bail!("biological segment identity changes between SRA spots");
        }
        self.segments[role] = Some(sid);
        if role == 1 && self.segments[0].is_some_and(|first| first >= sid) {
            bail!("paired SRA biological segments are ambiguous or reordered");
        }
        let normalized = if self.paired {
            format!("@{}.{rid}/{}\n", self.run, role + 1)
        } else {
            format!("@{}.{rid}\n", self.run)
        };
        write(role, normalized.as_bytes())?;
        write(role, seq)?;
        write(role, b"\n+\n")?;
        write(role, qual)?;
        write(role, b"\n")?;
        self.records += 1;
        Ok(())
    }
    pub fn finish(self) -> Result<u64> {
        let expected = self.total * if self.paired { 2 } else { 1 };
        if !self.line.is_empty() || !self.record.is_empty() || self.records != expected {
            bail!(
                "incomplete xsra output: expected {expected} biological reads, received {}",
                self.records
            );
        }
        Ok(self.records)
    }
}
