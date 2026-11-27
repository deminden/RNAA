//! Canonical, data-only DE tables. Numeric columns retain f64 bits; explicit
//! validity bytes distinguish missing results from real zeroes or NaNs. This
//! narrow columnar contract is separate from the large expression-matrix format.
mod reader;
mod writer;
pub use reader::{TableReader, TableRow, TableShape};
pub use writer::{TableValues, write};

const WINDOW: u64 = 1024;
const OVERHEAD: u64 = 1024 * 1024;
// Covers the bounded HDF5 parser/cache, numerical windows, and export buffers.
const EXPORT_WORK_MEMORY: u64 = 16 * 1024 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TableKind {
    DeResults,
    SizeFactors,
}
impl TableKind {
    pub fn columns(self) -> &'static [&'static str] {
        match self {
            Self::DeResults => &[
                "baseMean",
                "log2FoldChange",
                "lfcSE",
                "stat",
                "pvalue",
                "padj",
            ],
            Self::SizeFactors => &["size_factor"],
        }
    }
    fn tag(self) -> u32 {
        match self {
            Self::DeResults => 1,
            Self::SizeFactors => 2,
        }
    }
    pub fn row_header(self) -> &'static str {
        match self {
            Self::DeResults => "gene_id",
            Self::SizeFactors => "sample",
        }
    }
    fn required(self, column: usize) -> bool {
        self == Self::SizeFactors || column == 0
    }
}

#[cfg(test)]
mod tests;
