//! Project-backed analysis stages.
#![forbid(unsafe_code)]
pub mod abundance;
pub mod analysis_request;
pub mod analysis_tables;
pub mod corr;
pub mod deseq2;
pub mod tximport;

pub mod matrix_io;
pub mod sample_plan;

use rnaa_storage::engines;
