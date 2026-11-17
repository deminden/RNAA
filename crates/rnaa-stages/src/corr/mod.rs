//! Matrix adjustment, correlation output and module enrichment have separate contracts.
mod adjust_stream;
mod adjustment;
mod edge_stats;
pub use edge_stats::{
    applies as edge_statistics_apply, correlation_degrees_of_freedom,
    p_value as correlation_p_value,
};
mod annotations;
mod io_budget;
#[doc(hidden)]
pub mod kernels;
mod matrix_input;
pub use annotations::{
    CorrelationAnnotationPlan, annotate_correlation_with_plan_checked,
    preflight_correlation_annotations_checked,
};
mod limits;
mod model_inputs;
mod modules;
pub use model_inputs::{
    CORRELATION_INPUT_CONTRACT_VERSION, CorrelationHeaderPlan, CorrelationModelInputPlan,
    CorrelationModelPreparationPlan, MetadataInputPlan, preflight_model_inputs_checked,
    preflight_model_inputs_read_source_checked,
    prepare_residualization_read_source_with_plan_checked,
    prepare_residualization_with_plan_checked, read_correlation_samples_checked,
};
mod network;
mod prepared;
mod residualize;
mod selection;
mod stream;

pub use adjust_stream::{Adjustment, adjust_matrix_streaming};
pub use adjustment::{
    AdjustmentPlan, adjust_matrix_read_source_with_plan_checked, adjust_matrix_with_plan_checked,
    preflight_adjustment_checked, preflight_adjustment_read_source_checked,
    preflight_adjustment_source_checked,
};
pub use limits::{AdjustmentEstimate, CorrelationEstimate, CorrelationLimits, estimate_adjustment};
pub use modules::{
    DEFAULT_MODULE_NEIGHBORS, MODULE_ALGORITHM_VERSION, ModuleGseaParams, ModuleGseaPlan,
    ModuleScore, preflight_module_gsea_checked, preflight_module_gsea_source_checked,
    run_module_gsea, run_module_gsea_with_limits, run_module_gsea_with_plan_checked,
    standardized_module_score, validate_module_gsea, validate_module_gsea_plan_checked,
};
pub use network::{
    BudgetedCorrelator, CORRELATION_ALGORITHM_VERSION, CorrelationSpec, MinCorrCorrelator,
};
pub use residualize::{
    Residualizer, prepare_residualization, prepare_residualization_budgeted,
    prepare_residualization_budgeted_checked, prepare_residualization_exact,
};
pub use selection::{
    GENE_SELECTION_ALGORITHM_VERSION, GeneSelectionPlan,
    preflight_gene_selection_annotated_checked, preflight_gene_selection_checked,
    preflight_gene_selection_read_source_checked, preflight_gene_selection_source_checked,
    select_genes_read_source_with_plan_checked, select_genes_with_plan_checked,
};
