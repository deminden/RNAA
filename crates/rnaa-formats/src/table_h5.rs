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
    /// Tests of transcripts, and of how a gene's transcripts share its reads.
    TranscriptResults,
}
/// Name of the last exported column of a contrast's table.
pub const ESTIMABILITY: &str = "estimability";
/// Columns of a transcript table if genes were selected first.
pub const STAGEWISE: [&str; 2] = ["stagewisePadj", "usageStagewisePadj"];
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
            Self::TranscriptResults => &[
                "baseMean",
                "log2FoldChange",
                "lfcSE",
                "stat",
                "pvalue",
                "padj",
                "overdispersion",
                "usageLog2FoldChange",
                "usagePvalue",
                "usagePadj",
                "geneUsagePadj",
            ],
        }
    }
    fn tag(self) -> u32 {
        match self {
            Self::DeResults => 1,
            Self::SizeFactors => 2,
            Self::TranscriptResults => 3,
        }
    }
    pub fn row_header(self) -> &'static str {
        match self {
            Self::DeResults => "gene_id",
            Self::SizeFactors => "sample",
            Self::TranscriptResults => "transcript_id",
        }
    }
    /// What the two annotation columns hold.
    pub(crate) fn annotation_headers(self) -> [&'static str; 2] {
        match self {
            Self::TranscriptResults => ["gene_id", "gene_symbol"],
            _ => ["gene_symbol", "gene_biotype"],
        }
    }
    fn required(self, column: usize) -> bool {
        self == Self::SizeFactors || column == 0
    }
}

#[cfg(test)]
mod tests;
