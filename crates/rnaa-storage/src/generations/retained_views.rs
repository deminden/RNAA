//! Shared views that earlier releases added to committed generations. The
//! command that made them is gone; their ownership receipts are still read.
use super::*;
use crate::{shared_store::ViewMethod, util::sha256_hex as digest};
use serde::{Deserialize, Serialize};
pub(crate) mod catalog;

pub(crate) fn metadata_limit(db: &Database) -> Result<usize> {
    db.inspection_limits
        .map(|l| usize::try_from(l.max_json_bytes))
        .transpose()
        .map(|l| l.unwrap_or(catalog::MAX_OWNER_DOCUMENT))
        .context("retained metadata limit exceeds address space")
}
