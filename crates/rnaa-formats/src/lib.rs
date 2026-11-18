//! RNAA file formats: native HDF5 matrices, quantification and tables.
// `deny`, not `forbid`: ndarray's `s!` macro carries an inner allow.
#![deny(unsafe_code)]
pub mod anndata;
mod hdf_source;
pub mod matrix;
pub mod matrix_h5;
pub mod quant_h5;
pub mod table_h5;
