//! Values that determine the fitted model, separate from source/schema witnesses.
use super::{DesignContract, Purpose, ResolvedContrast};
use rnaa_core::metadata::FrozenColumn;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Serialize)]
struct MetadataView<'a> {
    schema: &'a rnaa_core::metadata::MetadataConfig,
    columns: &'a BTreeMap<String, FrozenColumn>,
}

#[derive(Serialize)]
struct ContractView<'a> {
    schema_version: u32,
    formula: &'a str,
    purpose: Purpose,
    samples: &'a [String],
    metadata: MetadataView<'a>,
    coefficient_names: &'a [String],
    matrix: &'a [f64],
    offsets: &'a [f64],
    factor_references: &'a BTreeMap<String, String>,
    rank: usize,
    residual_degrees_of_freedom: usize,
    contrasts: &'a [ResolvedContrast],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScientificDesign {
    pub schema_version: u32,
    pub formula: String,
    pub purpose: Purpose,
    pub samples: Vec<String>,
    pub columns: BTreeMap<String, FrozenColumn>,
    pub coefficient_names: Vec<String>,
    pub matrix: Vec<f64>,
    pub offsets: Vec<f64>,
    pub factor_references: BTreeMap<String, String>,
    pub rank: usize,
    pub residual_degrees_of_freedom: usize,
    pub contrasts: Vec<ResolvedContrast>,
}

impl ScientificDesign {
    /// Reuse the already frozen model without cloning its metadata or rebuilding
    /// the formula. Field order matches DesignContract's persisted encoding.
    /// Borrow this prepared design with the current metadata schema for output.
    /// The caller verifies the frozen input witnesses and schema before use;
    /// this projection does not validate metadata or fit the numerical model.
    pub fn contract_view<'a>(
        &'a self,
        schema: &'a rnaa_core::metadata::MetadataConfig,
    ) -> impl Serialize + 'a {
        ContractView {
            schema_version: self.schema_version,
            formula: &self.formula,
            purpose: self.purpose,
            samples: &self.samples,
            metadata: MetadataView {
                schema,
                columns: &self.columns,
            },
            coefficient_names: &self.coefficient_names,
            matrix: &self.matrix,
            offsets: &self.offsets,
            factor_references: &self.factor_references,
            rank: self.rank,
            residual_degrees_of_freedom: self.residual_degrees_of_freedom,
            contrasts: &self.contrasts,
        }
    }
}

impl DesignContract {
    pub fn scientific(&self) -> ScientificDesign {
        ScientificDesign {
            schema_version: 1,
            formula: self.formula.clone(),
            purpose: self.purpose,
            samples: self.samples.clone(),
            columns: self.metadata.columns.clone(),
            coefficient_names: self.coefficient_names.clone(),
            matrix: self.matrix.clone(),
            offsets: self.offsets.clone(),
            factor_references: self.factor_references.clone(),
            rank: self.rank,
            residual_degrees_of_freedom: self.residual_degrees_of_freedom,
            contrasts: self.contrasts.clone(),
        }
    }
}
