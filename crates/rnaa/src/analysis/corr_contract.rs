//! The complete current correlation output contract, shared by reuse and copying.
use super::reuse::OutputContract;
use rnaa_stages::corr::{MODULE_TABLES, correlation_annotation_output, network_output};
use rnaa_storage::{
    ProjectConfig,
    model::{ArtifactKind, StageOutput},
};
use std::path::{Path, PathBuf};

pub(super) const DESCRIPTOR: &str = "rnaa_corr_request.json";

pub(super) struct Contract {
    tables: Vec<(ArtifactKind, &'static str)>,
    pub residualize: bool,
    pub modules: bool,
}
impl Contract {
    pub fn new(config: &ProjectConfig, annotation: bool) -> Self {
        let mode = config.corr.output.value();
        let network = network_output(mode);
        let mut tables = vec![network];
        if annotation {
            tables.extend(correlation_annotation_output(network));
        }
        let modules = config.corr.modules.is_some();
        if modules {
            tables.extend(MODULE_TABLES);
            if annotation {
                tables.extend(
                    MODULE_TABLES
                        .into_iter()
                        .filter_map(correlation_annotation_output),
                );
            }
        }
        Self {
            tables,
            residualize: config.corr.adjust == rnaa_storage::config::Adjustment::Residualize,
            modules,
        }
    }
    pub fn data_outputs<'a>(
        &'a self,
        corr: &Path,
        subject: &str,
    ) -> impl Iterator<Item = StageOutput> + use<'a> {
        let directory = corr.join(subject);
        std::iter::once((
            ArtifactKind::AdjustedMatrix,
            corr.join("adjusted_matrix.h5"),
        ))
        .chain(
            self.tables
                .iter()
                .map(move |(kind, name)| (*kind, directory.join(name))),
        )
    }
    pub fn metadata(&self, corr: &Path, subject: &str) -> impl Iterator<Item = PathBuf> + use<> {
        self.residualize
            .then(|| corr.join("model_design.json"))
            .into_iter()
            .chain(
                self.modules
                    .then(|| corr.join(subject).join("module_fgsea_manifest.json")),
            )
    }
    pub fn output_contract(&self, corr: &Path, subject: &str, manifest: PathBuf) -> OutputContract {
        OutputContract {
            descriptor: corr.join(subject).join(DESCRIPTOR),
            manifest,
            payloads: self
                .data_outputs(corr, subject)
                .map(|(_, path)| path)
                .chain(self.metadata(corr, subject))
                .collect(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Result;
    use rnaa_storage::config::Adjustment;
    use std::fs;

    #[test]
    fn current_edge_contract_requires_native_outputs() -> Result<()> {
        let root = tempfile::tempdir()?;
        let directory = root.path().join("project");
        fs::create_dir(&directory)?;
        let mut config = ProjectConfig::default();
        config.corr.adjust = Adjustment::None;
        config.corr.output = "edges:topk=5".parse()?;
        let contract = Contract::new(&config, true);
        for name in ["edges_topk", "edges_topk_annotated"] {
            fs::write(directory.join(format!("{name}.tsv")), "gene_a\tgene_b\tr\n")?;
        }
        assert_eq!(
            contract
                .output_contract(root.path(), "project", root.path().join("project.json"))
                .payloads[1..],
            [
                directory.join("edges_topk.h5"),
                directory.join("edges_topk_annotated.h5"),
            ]
        );
        Ok(())
    }
}
