//! Numerical routines whose results must not depend on the platform math library.
//!
//! Both are small adaptations of upstream code, kept here so RNAA can use the
//! published `statrs` and `nalgebra` crates. See the module notices for sources
//! and licenses.
pub(crate) mod beta;
pub(crate) mod svd;
