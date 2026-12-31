//! Reads of both mates that must stay together.
use super::*;

pub(super) struct MateProgress<'a> {
    pub(super) mate: usize,
    pub(super) bounds: StreamingBounds,
    pub(super) budget: &'a DecodeBudget<'a>,
    pub(super) admit_shape: Option<&'a ShapeAdmission<'a>>,
    pub(super) batch_records: u64,
    pub(super) packed: PackedBatch,
    pub(super) observed: FastqSummary,
    pub(super) max_scratch_bytes: u64,
    pub(super) lane_records: u64,
    pub(super) read_ids: Sha256,
    pub(super) prefix: Option<ReplayPrefix>,
}

impl MateProgress<'_> {
    pub(super) fn read_record(
        &mut self,
        record: &mut reader::Record,
        input: &mut dyn BufRead,
        limits: FastqLimits,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let bounds = &mut self.bounds;
        let admit = self.admit_shape;
        let mate = self.mate;
        let packed_bytes = self.packed.bases;
        let budget = self.budget;
        let max_scratch_bytes = self.max_scratch_bytes;
        let pairing = self.observed.paired.then_some(&mut self.read_ids);
        record.read(
            input,
            limits,
            &mut self.observed,
            fence,
            pairing,
            |bytes, observed| {
                if bytes > bounds.max_mate_record_bytes[mate] {
                    // Only scratch bytes change before the record is complete.
                    let mut partial = observed.clone();
                    partial.max_mate_record_bytes[mate] = max_scratch_bytes;
                    partial.max_record_bytes = bytes;
                    if partial.fragments == 0 {
                        partial.min_sequence_bytes = bounds.min_mate_sequence_bytes[mate];
                    }
                    grow_shape(bounds, admit, mate, &partial, packed_bytes, budget)?;
                }
                budget.reserve_record_buffer(mate, bytes)
            },
        )
    }

    pub(super) fn validate_plain_prefix(
        &mut self,
        bytes: &[u8],
        limits: FastqLimits,
    ) -> Result<usize> {
        let mut accepted = 0;
        while let Some(record) = reader::PlainRecord::get(&bytes[accepted..]) {
            record.observe(limits, &mut self.observed)?;
            if self.observed.paired {
                reader::hash_read_id(&mut self.read_ids, record.lines[0]);
            }
            let wire = record.bytes as u64;
            self.accept_record((wire, wire), wire, record.bytes, record.lines[1].len() - 1)?;
            accepted += record.bytes;
        }
        Ok(accepted)
    }

    pub(super) fn accept_record(
        &mut self,
        (wire, scratch): (u64, u64),
        normalized: u64,
        emitted: usize,
        sequence_bytes: usize,
    ) -> Result<()> {
        if self.batch_records != 0 {
            // Mapper batches continue across lane boundaries and start at the
            // first record, including any replayed orientation prefix.
            self.observed.note_packed(
                self.mate,
                sequence_bytes,
                self.batch_records,
                &mut self.packed,
            )?;
        }
        self.observed.fragments += 1;
        self.observed.note_normalized(self.mate, normalized)?;
        if let Some(prefix) = &mut self.prefix {
            match prefix.original_remaining.checked_sub(normalized) {
                Some(remaining) => {
                    prefix.original_remaining = remaining;
                    prefix.buffered_bytes += emitted;
                }
                None => prefix.original_remaining = 0,
            }
        }
        self.max_scratch_bytes = self.max_scratch_bytes.max(scratch);
        self.check_bounds(scratch)?;
        self.budget
            .count(self.mate, wire, normalized, &self.observed)?;
        self.lane_records += 1;
        Ok(())
    }

    pub(super) fn check_bounds(&mut self, record_bytes: u64) -> Result<()> {
        let seen = &self.observed;
        if !self
            .bounds
            .covers(self.mate, seen, record_bytes, self.packed.bases)
        {
            if let Some(limit) = self.bounds.decoded_bytes[self.mate]
                && seen.decoded_bytes > limit
            {
                return Err(super::super::decoded_limit_exceeded(limit));
            }
            let mut needed = seen.clone();
            needed.max_mate_record_bytes[self.mate] = self.max_scratch_bytes;
            needed.max_record_bytes = record_bytes;
            grow_shape(
                &mut self.bounds,
                self.admit_shape,
                self.mate,
                &needed,
                self.packed.bases,
                self.budget,
            )?;
        }
        Ok(())
    }
}
