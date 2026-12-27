//! Runs whose reads do not fit their declared layout.
use rnaa_storage::layout::{LayoutAdvice, LayoutEvidence, LayoutMismatch};

/// How to give a layout by hand.
pub(crate) const BY_HAND: &str = "add a metadata table with the columns run_accession and library_layout using `rnaa add --metadata FILE`, then run `rnaa resolve`";

/// Reads that cannot be two mates of a fragment.
pub(crate) fn not_mates(run: &str, evidence: LayoutEvidence, reason: &str) -> anyhow::Error {
    LayoutMismatch {
        message: format!(
            "{run} is {evidence}, and {reason}. One of the reads is probably a barcode, a molecular identifier or an index read, not a mate, so RNAA does not pair them. Reads that an archive marks as technical are left out before this comparison"
        ),
        advice: LayoutAdvice {
            evidence,
            suggested_layout: None,
        },
        rule: None,
    }
    .into_error()
}
