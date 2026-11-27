//! Values that determine the fitted model, separate from source/schema witnesses.
use super::{DesignContract, Purpose, ResolvedContrast};
use crate::metadata::{FrozenColumn, FrozenMetadata, MetadataConfig};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::collections::BTreeMap;

#[derive(PartialEq, Serialize)]
struct MetadataView<'a> {
    schema: &'a MetadataConfig,
    columns: &'a BTreeMap<String, FrozenColumn>,
}

#[derive(PartialEq, Serialize)]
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

// Request digests use the historical flat `columns` field. Serde reads
// and writes the contract directly through this field mapping.
#[derive(Serialize, Deserialize)]
#[serde(remote = "DesignContract", deny_unknown_fields)]
struct RequestEncoding {
    schema_version: u32,
    formula: String,
    purpose: Purpose,
    samples: Vec<String>,
    #[serde(rename = "columns", with = "request_columns")]
    metadata: FrozenMetadata,
    coefficient_names: Vec<String>,
    matrix: Vec<f64>,
    offsets: Vec<f64>,
    factor_references: BTreeMap<String, String>,
    rank: usize,
    residual_degrees_of_freedom: usize,
    contrasts: Vec<ResolvedContrast>,
}

mod request_columns {
    use super::*;

    pub fn serialize<S: Serializer>(
        metadata: &FrozenMetadata,
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        metadata.columns.serialize(serializer)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<FrozenMetadata, D::Error> {
        Ok(FrozenMetadata {
            schema: MetadataConfig::default(),
            columns: BTreeMap::deserialize(deserializer)?,
        })
    }
}

#[derive(Serialize)]
#[serde(transparent)]
struct RequestRef<'a>(#[serde(serialize_with = "RequestEncoding::serialize")] &'a DesignContract);

pub fn serialize<S: Serializer>(model: &DesignContract, serializer: S) -> Result<S::Ok, S::Error> {
    RequestEncoding::serialize(model, serializer)
}

pub fn deserialize<'de, D: Deserializer<'de>>(deserializer: D) -> Result<DesignContract, D::Error> {
    RequestEncoding::deserialize(deserializer)
}

pub mod optional {
    use super::*;

    #[derive(Deserialize)]
    #[serde(transparent)]
    struct Request(#[serde(deserialize_with = "RequestEncoding::deserialize")] DesignContract);

    pub fn serialize<S: Serializer>(
        model: &Option<DesignContract>,
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        model.as_ref().map(RequestRef).serialize(serializer)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Option<DesignContract>, D::Error> {
        Ok(Option::<Request>::deserialize(deserializer)?.map(|model| model.0))
    }
}

impl DesignContract {
    /// Serialize the model fields hashed in requests, omitting configuration witnesses.
    pub fn scientific(&self) -> impl Serialize + '_ {
        RequestRef(self)
    }

    /// Compare the scientific fields independently of the configured schema.
    pub fn same_model(&self, other: &Self) -> bool {
        let schema = &self.metadata.schema;
        self.view(schema) == other.view(schema)
    }

    /// Reuse the already frozen model without cloning its metadata or rebuilding
    /// the formula. Field order matches DesignContract's persisted encoding.
    /// Borrow this prepared design with the current metadata schema for output.
    /// The caller verifies the frozen input witnesses and schema before use;
    /// this projection does not validate metadata or fit the numerical model.
    pub fn contract_view<'a>(&'a self, schema: &'a MetadataConfig) -> impl Serialize + 'a {
        self.view(schema)
    }

    fn view<'a>(&'a self, schema: &'a MetadataConfig) -> ContractView<'a> {
        ContractView {
            schema_version: self.schema_version,
            formula: &self.formula,
            purpose: self.purpose,
            samples: &self.samples,
            metadata: MetadataView {
                schema,
                columns: &self.metadata.columns,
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recorded_request_round_trips_in_digest_order() -> anyhow::Result<()> {
        #[derive(Serialize, Deserialize)]
        #[serde(transparent)]
        struct Recorded(#[serde(with = "super")] DesignContract);

        let encoded = concat!(
            r#"{"schema_version":1,"formula":"~age","purpose":"correlation","#,
            r#""samples":["s"],"columns":{"age":{"type":"numeric","values":[21.0]}},"#,
            r#""coefficient_names":["age"],"matrix":[21.0],"offsets":[],"#,
            r#""factor_references":{},"rank":1,"residual_degrees_of_freedom":0,"contrasts":[]}"#,
        );
        let mut request: Recorded = serde_json::from_str(encoded)?;
        let schema = MetadataConfig {
            minimum_replicates: 7,
            ..Default::default()
        };
        let published: DesignContract =
            serde_json::from_str(&serde_json::to_string(&request.0.contract_view(&schema))?)?;
        request.0.metadata.schema.minimum_replicates = 3;
        assert_eq!(published.metadata.schema, schema);
        assert!(published.same_model(&request.0));
        assert_eq!(serde_json::to_string(&request)?, encoded);
        assert_eq!(serde_json::to_string(&published.scientific())?, encoded);
        Ok(())
    }
}
