//! Bound names from frame labels, without multiplying sample values by columns.
use anyhow::{Context, Result};
use rnaa_core::metadata::{FrozenColumn, FrozenMetadata};

pub(super) struct FrameNames {
    original: u128,
    total: u128,
}
impl FrameNames {
    pub(super) fn new(metadata: &FrozenMetadata, check: &impl Fn() -> Result<()>) -> Result<Self> {
        // Includes the intercept and the synthetic intercept-only frame column.
        let mut original = 128_u128;
        for (name, column) in &metadata.columns {
            check()?;
            let mut label = 0_u128;
            if let FrozenColumn::Factor {
                levels,
                values,
                reference,
            } = column
            {
                // Values are visited without cloning: also cover externally
                // constructed frames with an incomplete declared-level list.
                for (index, value) in levels.iter().chain(values).chain([reference]).enumerate() {
                    if index.is_multiple_of(1024) {
                        check()?;
                    }
                    label = label.max(value.len() as u128);
                }
            }
            // Treatment names contain both the selected and reference level.
            // The factor of four covers quoting/name normalization; separators,
            // ordered-polynomial suffixes and fixed labels get their own margin.
            let bytes = (name.len() as u128)
                .checked_add(label.checked_mul(2).context("model label bound overflow")?)
                .and_then(|bytes| bytes.checked_mul(4))
                .and_then(|bytes| bytes.checked_add(128))
                .context("model frame name bound overflow")?;
            original = original
                .checked_add(bytes)
                .context("model frame name bound overflow")?;
        }
        Ok(Self {
            original,
            total: original,
        })
    }

    pub(super) fn observe_transform(&mut self, name: &str, source: &str) -> Result<()> {
        // A nested relevel may substitute a reference label from metadata.
        // Charge the original name surface once per nested call, along with
        // normalized literal source. Counting quoted/group parentheses only
        // overestimates this depth. Repeated sample rows do not multiply names.
        let nesting = source.bytes().filter(|byte| *byte == b'(').count() as u128 + 1;
        let copies = if name.eq_ignore_ascii_case("poly") {
            16 // maximum degree accepted by the pinned native engine
        } else {
            1
        };
        let calculate = || -> Option<u128> {
            self.original
                .checked_add((source.len() as u128).checked_mul(8)?)?
                .checked_add(128)?
                .checked_mul(nesting)?
                .checked_mul(copies)
        };
        self.total = self
            .total
            .checked_add(calculate().context("derived model name bound overflow")?)
            .context("derived model name bound overflow")?;
        Ok(())
    }

    pub(super) fn coefficient_bytes(&self) -> u128 {
        // One native coefficient can join every frame variable once. Charging
        // all original/derived pieces also covers dot and subtraction frames.
        self.total
    }
}
