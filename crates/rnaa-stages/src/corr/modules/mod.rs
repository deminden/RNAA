//! Module workflows keep graph membership, PCA scores and reporting independent.
mod admission;
mod output;
pub use output::MODULE_TABLES;
use rnaa_analysis::modules::{graph, ora};
mod plan;
pub use plan::{ModuleGseaPlan, preflight_module_gsea};
mod workflow;
pub use workflow::{run_module_gsea, validate_module_gsea_plan};

pub const MODULE_ALGORITHM_VERSION: u32 = 4;
