//! Data-only native matrices with bounded, chunk-aligned numerical I/O.
//! Axes are UTF-8 offsets/bytes; numerical values are flat row-major arrays so a
//! very wide row never forces a raw read larger than one 64 KiB chunk.
mod plan;
mod reader;
mod writer;
pub use plan::MatrixPlan;
pub use reader::{MatrixProjection, MatrixReader, MatrixShape};
pub use writer::MatrixWriter;

pub const CELL_WINDOW: u64 = 8192;
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MatrixKind {
    Counts,
    Expression,
    DenseCorrelation,
}
impl MatrixKind {
    pub(crate) fn tag(self) -> u32 {
        match self {
            Self::Counts => 1,
            Self::Expression => 2,
            Self::DenseCorrelation => 3,
        }
    }
    pub(crate) fn element_bytes(self) -> u64 {
        if self == Self::Counts { 4 } else { 8 }
    }
}

#[cfg(test)]
mod tests;
