//! Ingest and analysis stages.
// `deny`, not `forbid`: ndarray's `s!` macro carries an inner allow.
#![deny(unsafe_code)]
pub mod abundance;
pub mod abundance_source;
pub mod analysis_request;
pub mod analysis_tables;
pub mod cleanup;
pub mod corr;
pub mod deseq2;
pub mod design;
pub mod download;
pub mod engines;
pub mod extract;
pub mod fastq;
pub mod format_conversion;
mod frozen_hdf5;
mod http_transfer;
pub mod payload_publication;
pub mod preprocess;
pub mod quant;
pub mod refs;
pub mod resolver;
pub mod tximport;

pub mod matrix_io;
pub mod matrix_source;
