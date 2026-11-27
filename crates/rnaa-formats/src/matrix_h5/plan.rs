use super::{CELL_WINDOW, MatrixKind};
use crate::chunked_h5::{MAX_FILTERED_CHUNKS, chunk_storage_bound};
use anyhow::{Context, Result, bail};

/// File-growth and label bounds are fixed before any numerical output exists.
/// Appending only full chunks (and one final tail) never relocates old chunks.
#[derive(Debug, Clone, Copy)]
pub struct MatrixPlan {
    pub rows: u64,
    pub columns: u64,
    pub kind: MatrixKind,
    pub annotated: bool,
    pub(crate) label_bytes: u64,
    pub(crate) metadata_bytes: u64,
    pub(crate) deflate: bool,
    pub output_bytes: u64,
}
impl MatrixPlan {
    /// Use the actual axes and annotation sizes when they are already available.
    pub fn from_labels(
        kind: MatrixKind,
        rows: &[String],
        columns: &[String],
        annotations: Option<&[(&str, &str)]>,
    ) -> Result<Self> {
        Self::new(
            rows.len() as u64,
            columns.len() as u64,
            kind,
            annotations.is_some(),
            Self::labels_size(rows, columns, annotations)?,
        )
    }

    /// `label_bytes` includes all UTF-8 bytes and all u64 boundary arrays for
    /// both axes and, when present, the two annotation columns.
    pub fn new(
        rows: u64,
        columns: u64,
        kind: MatrixKind,
        annotated: bool,
        label_bytes: u64,
    ) -> Result<Self> {
        let cells = rows
            .checked_mul(columns)
            .context("matrix dimension overflow")?;
        if rows == 0 || columns == 0 || (kind == MatrixKind::DenseCorrelation && rows != columns) {
            bail!("matrix dimensions must be nonzero");
        }
        let chunks = cells.div_ceil(CELL_WINDOW);
        // The library's canonical Extensible Array uses 32-bit geometry. This
        // limit is >35 trillion cells; don't silently wrap its index capacity.
        if chunks > u32::MAX as u64 {
            bail!("matrix exceeds native chunk-index capacity");
        }
        let deflate = matches!(kind, MatrixKind::Counts | MatrixKind::DenseCorrelation)
            && chunks <= MAX_FILTERED_CHUNKS;
        // Allow 128 per chunk for filtered or raw records,
        // rounded data blocks, page checksums, super-block pointers and bitmaps,
        // plus a fixed object-header/index allowance. Two copies of that whole
        // allowance let every append reserve its worst metadata growth BEFORE
        // it writes. This contract depends on pinned hdf5-pure EA geometry.
        let metadata_bytes = chunks
            .checked_mul(128)
            .and_then(|n| n.checked_add(1024 * 1024))
            .context("matrix metadata size overflow")?;
        let output_bytes = chunks
            .checked_mul(chunk_output_bytes(kind, deflate))
            .and_then(|n| n.checked_add(metadata_bytes.checked_mul(2)?))
            // Creating all labels in one final commit can retain old headers
            // while publishing replacements. Numerical chunks are not copied.
            .and_then(|n| n.checked_add(label_bytes.checked_mul(3)?))
            .context("matrix output size overflow")?;
        Ok(Self {
            rows,
            columns,
            kind,
            annotated,
            label_bytes,
            metadata_bytes,
            deflate,
            output_bytes,
        })
    }
    /// Includes bounded editor/index caches and the final label commit. Native
    /// computation reserves its own numerical matrices/stripes separately.
    pub fn working_bytes(self) -> Result<u64> {
        (64_u64 * 1024 * 1024)
            .checked_add(
                self.metadata_bytes
                    .checked_mul(2)
                    .context("matrix metadata memory overflow")?,
            )
            .and_then(|n| n.checked_add(self.label_bytes.checked_mul(3)?))
            .context("matrix writer memory overflow")
    }
    pub fn cells(self) -> u64 {
        self.rows * self.columns
    }

    pub(super) fn chunk_output_bytes(self) -> u64 {
        chunk_output_bytes(self.kind, self.deflate)
    }
    pub fn labels_size(
        rows: &[String],
        columns: &[String],
        annotations: Option<&[(&str, &str)]>,
    ) -> Result<u64> {
        if annotations.is_some_and(|a| a.len() != rows.len()) {
            bail!("matrix annotations differ from row dimensions");
        }
        let arrays = if annotations.is_some() { 3_u64 } else { 1 };
        let offsets = (rows.len() as u64)
            .checked_add(1)
            .and_then(|n| n.checked_mul(arrays))
            .and_then(|n| n.checked_add(columns.len() as u64 + 1))
            .and_then(|n| n.checked_mul(8))
            .context("matrix label size overflow")?;
        rows.iter()
            .chain(columns)
            .map(|s| s.len() as u64)
            .chain(
                annotations
                    .into_iter()
                    .flatten()
                    .flat_map(|a| [a.0.len() as u64, a.1.len() as u64]),
            )
            .try_fold(offsets, |sum, n| {
                sum.checked_add(n).context("matrix label size overflow")
            })
    }
}

fn chunk_output_bytes(kind: MatrixKind, deflate: bool) -> u64 {
    chunk_storage_bound(CELL_WINDOW * kind.element_bytes(), deflate)
}
