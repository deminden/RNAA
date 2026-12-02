//! Matrix adjustment, correlation output and module enrichment have separate contracts.
mod adjustment;
mod annotations;
mod edge_stats;
mod matrix_input;
pub use annotations::{
    CorrelationAnnotationPlan, annotate_correlation_with_plan, correlation_annotation_output,
    preflight_correlation_annotations,
};
mod limits;
pub(crate) use limits::inspect_table_shape_reader;
mod model_inputs;
mod modules;
pub use model_inputs::{
    CORRELATION_INPUT_CONTRACT_VERSION, CorrelationHeaderPlan, CorrelationModelInputPlan,
    CorrelationModelPreparationPlan, MetadataInputPlan, preflight_model_inputs,
    prepare_residualization,
};
mod network;
use rnaa_analysis::correlation::Prepared;
mod selection;
mod stream;

pub use adjustment::{AdjustmentPlan, adjust_matrix, preflight_adjustment};
pub use limits::{CorrelationEstimate, CorrelationLimits};
pub use modules::{
    MODULE_ALGORITHM_VERSION, MODULE_TABLES, ModuleGseaPlan, preflight_module_gsea, run_module_gsea,
};
pub(crate) use network::CORRELATION_ALGORITHM_VERSION;
pub use network::{CorrelationInput, CorrelationPlan, CorrelationSpec, network_output};
pub use selection::{
    GENE_SELECTION_ALGORITHM_VERSION, GeneSelectionPlan, preflight_gene_selection, select_genes,
};

/// Tables and metadata authenticated while producing them.
#[derive(Debug, Default)]
pub struct ProducedTables {
    pub outputs: Vec<rnaa_storage::model::StageOutput>,
    pub witnesses: Vec<rnaa_storage::ManifestArtifact>,
}

fn tsv_writer<W: std::io::Write>(output: W) -> csv::Writer<W> {
    csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(output)
}

#[cfg(test)]
fn prepare_for_test(
    rows: Vec<Vec<f64>>,
    method: rnaa_storage::model::CorrelationMethod,
) -> Prepared {
    Prepared::new(rows, method, &rnaa_storage::Fence::never()).expect("valid test matrix")
}
