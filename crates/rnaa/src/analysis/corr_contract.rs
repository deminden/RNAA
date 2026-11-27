//! The complete current correlation output contract, shared by reuse and copying.
use rnaa_stages::corr::{MODULE_TABLES, network_output};
use rnaa_storage::{
    ProjectConfig, ProjectPaths,
    model::{ArtifactKind, OutputMode, StageOutput},
};
use std::path::{Path, PathBuf};

pub(super) struct Contract {
    tables: Vec<(ArtifactKind, &'static str)>,
    pub residualize: bool,
    pub modules: bool,
}
impl Contract {
    pub fn new(config: &ProjectConfig, annotation: bool) -> Self {
        let mode = config.corr.output.value();
        let mut tables = vec![network_output(mode)];
        if annotation {
            tables.extend(match mode {
                OutputMode::TopK { .. } => {
                    Some((ArtifactKind::CorrEdges, "edges_topk_annotated.h5"))
                }
                OutputMode::Threshold { .. } => {
                    Some((ArtifactKind::CorrEdges, "edges_threshold_annotated.h5"))
                }
                OutputMode::Dense => None,
            });
        }
        let modules = config.corr.modules.is_some();
        if modules {
            tables.extend(MODULE_TABLES);
            if annotation {
                tables.extend([
                    (ArtifactKind::CorrModules, "modules_top_genes_annotated.tsv"),
                    (
                        ArtifactKind::EnrichmentTable,
                        "module_t_values_annotated.tsv",
                    ),
                ]);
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
    pub fn payloads<'a>(
        &'a self,
        corr: &Path,
        subject: &str,
    ) -> impl Iterator<Item = PathBuf> + use<'a> {
        self.data_outputs(corr, subject)
            .map(|(_, path)| path)
            .chain(self.metadata(corr, subject))
    }
    pub fn required(&self, paths: &ProjectPaths, subject: &str) -> Vec<PathBuf> {
        self.payloads(&paths.corr_dir, subject)
            .chain([paths.manifest_path("corr", subject)])
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Result;
    use std::fs;

    #[test]
    fn current_edge_contract_requires_native_outputs() -> Result<()> {
        let root = tempfile::tempdir()?;
        let directory = root.path().join("project");
        fs::create_dir(&directory)?;
        let contract = Contract {
            tables: vec![
                network_output(&OutputMode::TopK { k: 5 }),
                (ArtifactKind::CorrEdges, "edges_topk_annotated.h5"),
            ],
            residualize: false,
            modules: false,
        };
        for name in ["edges_topk", "edges_topk_annotated"] {
            fs::write(directory.join(format!("{name}.tsv")), "gene_a\tgene_b\tr\n")?;
        }
        assert_eq!(
            contract
                .payloads(root.path(), "project")
                .skip(1)
                .collect::<Vec<_>>(),
            [
                directory.join("edges_topk.h5"),
                directory.join("edges_topk_annotated.h5"),
            ]
        );
        Ok(())
    }
}
