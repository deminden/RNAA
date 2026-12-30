//! RNAA file formats: native HDF5 matrices, quantification and tables.
#![forbid(unsafe_code)]
pub mod anndata;
pub mod bootstrap_h5;
mod chunked_h5;
pub mod delimited;
pub mod edge_h5;
mod hdf_output;
mod hdf_source;
mod hdf_strings;
pub mod matrix;
pub mod matrix_h5;
pub mod quant_h5;
pub mod run_draws;
pub mod table_h5;
pub mod unique_counts;
