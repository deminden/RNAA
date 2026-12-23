//! Numerical routines independent of RNAA's project catalog and storage.
#![forbid(unsafe_code)]

#[cfg(feature = "kernels")]
pub mod cohort_qc;
pub mod contrast;
pub mod correlation;
pub mod deseq2;
pub mod design;
pub mod metadata;
#[cfg(feature = "kernels")]
pub mod module_pca;
#[cfg(feature = "kernels")]
pub mod modules;
#[cfg(feature = "kernels")]
mod portable;
#[cfg(feature = "kernels")]
pub mod residual;
pub mod selection;
pub mod tximport;
