//! Model design and expansion bounds live in the catalog-independent analysis crate.
pub(crate) use rnaa_analysis::design::validate_replication_checked;
pub use rnaa_analysis::design::{
    CorrelationModelLimits, DesignContract, DesignFit, ModelExpansionEstimate, PreparedDesign,
    Purpose, ResolvedContrast, scientific,
};
