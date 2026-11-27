//! Shared representation of contiguous UTF-8 offsets and bytes in native HDF5.
use crate::{
    hdf_output::BYTE_WINDOW,
    hdf_source::{HdfSource, MAX_RAW_READ, dataset, integer},
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{Dataset, Layout, Source};
use rnaa_runtime::Fence;
use std::ops::Range;

const OFFSET_WINDOW: u64 = BYTE_WINDOW as u64 / 8;

pub(crate) struct StringArray {
    offsets: u64,
    bytes: u64,
    pub rows: u64,
    pub len: u64,
}

impl StringArray {
    pub fn open(file: &hdf5_pure::File, name: &str, rows: u64, source: &HdfSource) -> Result<Self> {
        let offsets = dataset(
            file,
            &format!("{name}_offsets"),
            integer(8),
            Some(
                rows.checked_add(1)
                    .context("native HDF5 string count overflow")?,
            ),
            source.len(),
        )?;
        let bytes = dataset(
            file,
            &format!("{name}_bytes"),
            integer(1),
            None,
            source.len(),
        )?;
        Ok(Self {
            offsets: location(&offsets)?,
            bytes: location(&bytes)?,
            rows,
            len: bytes.shape()?[0],
        })
    }

    pub fn validate_endpoints(&self, source: &HdfSource) -> Result<()> {
        if self.fixed_offsets::<8>(source, 0)? != [0; 8]
            || self.fixed_offsets::<8>(source, self.rows)? != self.len.to_le_bytes()
        {
            bail!("invalid native HDF5 string endpoints");
        }
        Ok(())
    }

    fn fixed_offsets<const N: usize>(&self, source: &HdfSource, start: u64) -> Result<[u8; N]> {
        let mut bytes = [0; N];
        source.decode(source.read_at(self.offsets + start * 8, &mut bytes))?;
        Ok(bytes)
    }

    fn read_offsets(&self, source: &HdfSource, start: u64, count: u64) -> Result<Vec<u8>> {
        source.read_exact_at(self.offsets + start * 8, (count * 8).try_into()?)
    }

    fn read_bytes(&self, source: &HdfSource, start: u64, count: u64) -> Result<Vec<u8>> {
        source.read_exact_at(self.bytes + start, count.try_into()?)
    }

    pub fn max_width(&self, source: &HdfSource, fence: &Fence<'_>) -> Result<u64> {
        let mut previous = 0;
        let mut max = 0;
        for start in (0..=self.rows).step_by(OFFSET_WINDOW as usize) {
            fence.poll()?;
            let count = OFFSET_WINDOW.min(self.rows + 1 - start);
            let data = self.read_offsets(source, start, count)?;
            for (i, raw) in data.as_chunks::<8>().0.iter().enumerate() {
                let next = u64::from_le_bytes(*raw);
                if (start == 0 && i == 0 && next != 0) || next < previous || next > self.len {
                    bail!("invalid native HDF5 string offsets");
                }
                max = max.max(next - previous);
                previous = next;
            }
        }
        if previous != self.len {
            bail!("invalid native HDF5 string endpoint");
        }
        Ok(max)
    }

    /// Visit the entire array without retaining decoded labels between windows.
    pub fn visit(
        &self,
        source: &HdfSource,
        fence: &Fence<'_>,
        mut visitor: impl FnMut(u64, &str) -> Result<()>,
    ) -> Result<()> {
        let window = OFFSET_WINDOW - 1; // Each batch needs one trailing offset.
        for start in (0..self.rows).step_by(window as usize) {
            fence.poll()?;
            self.visit_batch(
                source,
                start,
                window.min(self.rows - start),
                None,
                fence,
                |i, label| visitor(start + i as u64, label),
            )?;
        }
        source.finish_read(fence)
    }

    fn range(&self, source: &HdfSource, row: u64) -> Result<Range<u64>> {
        if row >= self.rows {
            bail!("native HDF5 string index exceeds its array");
        }
        let data = self.fixed_offsets::<16>(source, row)?;
        let (start, end) = data.split_at(8);
        let (start, end) = (
            u64::from_le_bytes(start.try_into()?),
            u64::from_le_bytes(end.try_into()?),
        );
        if start > end || end > self.len {
            bail!("invalid native HDF5 string offsets");
        }
        Ok(start..end)
    }

    pub fn get(&self, source: &HdfSource, row: u64, fence: &Fence<'_>) -> Result<String> {
        self.decode_label(source, self.range(source, row)?, fence)
    }

    fn decode_label(
        &self,
        source: &HdfSource,
        range: Range<u64>,
        fence: &Fence<'_>,
    ) -> Result<String> {
        let bytes = if range.end - range.start < BYTE_WINDOW as u64 {
            self.read_bytes(source, range.start, range.end - range.start)?
        } else {
            let mut output = Vec::new();
            for window in windows(range, fence) {
                let bytes = window?;
                output.extend(self.read_bytes(source, bytes.start, bytes.end - bytes.start)?);
            }
            output
        };
        String::from_utf8(bytes).context("native HDF5 string is not UTF-8")
    }

    /// Read contiguous spans for a numeric row window. Uncapped labels
    /// spanning multiple byte windows retain their cancellation checkpoints.
    pub fn visit_batch(
        &self,
        source: &HdfSource,
        start: u64,
        count: u64,
        identifier_limit: Option<u64>,
        fence: &Fence<'_>,
        mut visit: impl FnMut(usize, &str) -> Result<()>,
    ) -> Result<()> {
        let raw = self.read_offsets(source, start, count + 1)?;
        let offsets = raw.as_chunks::<8>().0;
        for pair in offsets.windows(2) {
            let end = u64::from_le_bytes(pair[1]);
            let width = end
                .checked_sub(u64::from_le_bytes(pair[0]))
                .context("invalid native HDF5 string offsets")?;
            if end > self.len || identifier_limit.is_some_and(|limit| width == 0 || width > limit) {
                bail!("native HDF5 string exceeds its bounded span");
            }
        }
        let span = identifier_limit.map_or((BYTE_WINDOW - 1) as u64, |_| MAX_RAW_READ as u64);
        let offset = |i| u64::from_le_bytes(offsets[i]);
        let mut first = 0;
        while first < count as usize {
            fence.poll()?;
            let base = offset(first);
            let last = first
                + offsets[first + 1..]
                    .partition_point(|end| u64::from_le_bytes(*end) - base <= span);
            if last == first {
                visit(
                    first,
                    &self.decode_label(source, base..offset(first + 1), fence)?,
                )?;
                first += 1;
                continue;
            }
            let bytes = self.read_bytes(source, base, offset(last) - base)?;
            for row in first..last {
                fence.check()?;
                let slice = (offset(row) - base) as usize..(offset(row + 1) - base) as usize;
                let label = std::str::from_utf8(&bytes[slice])
                    .context("native HDF5 string is not UTF-8")?;
                visit(row, label)?;
            }
            first = last;
        }
        Ok(())
    }

    /// Compare the validated offset arrays and payloads without a read per label.
    pub fn same_contents(
        &self,
        other: &Self,
        source: &HdfSource,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        if self.rows != other.rows || self.len != other.len {
            return Ok(false);
        }
        // Opening the array checked that its complete offset table fits the file.
        for (left, right, length) in [
            (self.offsets, other.offsets, (self.rows + 1) * 8),
            (self.bytes, other.bytes, self.len),
        ] {
            for range in windows(0..length, fence) {
                let bytes = range?;
                let count = (bytes.end - bytes.start) as usize;
                if source.read_exact_at(left + bytes.start, count)?
                    != source.read_exact_at(right + bytes.start, count)?
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

fn windows<'a>(
    range: Range<u64>,
    fence: &'a Fence<'_>,
) -> impl Iterator<Item = Result<Range<u64>>> + 'a {
    range.clone().step_by(BYTE_WINDOW).map(move |start| {
        let window = BYTE_WINDOW as u64;
        if range.end - range.start >= window {
            fence.poll()?;
        }
        Ok(start..start + window.min(range.end - start))
    })
}

fn location(data: &Dataset) -> Result<u64> {
    match data.layout()? {
        Layout::Contiguous {
            address: Some(address),
            ..
        } => Ok(address),
        Layout::Contiguous {
            address: None,
            size: 0,
        } => Ok(0),
        _ => bail!("native HDF5 strings must be contiguous"),
    }
}
