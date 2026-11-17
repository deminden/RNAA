//! The complete current correlation output contract, shared by reuse and copying.
use super::geneset::parse_output_mode;
use anyhow::Result;
use rnaa_core::{ProjectConfig, ProjectPaths, model::OutputMode};
use std::path::{Path, PathBuf};

pub(super) struct Contract {
    names: Vec<&'static str>,
    pub residualize: bool,
    pub modules: bool,
}
impl Contract {
    pub fn new(config: &ProjectConfig, annotation: bool) -> Result<Self> {
        let mut names = match parse_output_mode(&config.corr.output)? {
            OutputMode::Dense => vec!["corr_dense.h5"],
            OutputMode::TopK { .. } => {
                let mut names = vec!["edges_topk.tsv"];
                if annotation {
                    names.push("edges_topk_annotated.tsv");
                }
                names
            }
            OutputMode::Threshold { .. } => {
                let mut names = vec!["edges_threshold.tsv"];
                if annotation {
                    names.push("edges_threshold_annotated.tsv");
                }
                names
            }
        };
        let modules = config.corr.modules.is_some();
        if modules {
            names.extend(Self::module_tables());
            if annotation {
                names.extend([
                    "modules_top_genes_annotated.tsv",
                    "module_t_values_annotated.tsv",
                ]);
            }
        }
        Ok(Self {
            names,
            residualize: config.corr.adjust == "residualize",
            modules,
        })
    }
    pub fn module_tables() -> [&'static str; 6] {
        [
            "modules_top_genes.tsv",
            "module_t_values.tsv",
            "module_fgsea.tsv",
            "module_ora.tsv",
            "module_membership.tsv",
            "module_eigengenes.tsv",
        ]
    }
    pub fn data(&self, corr: &Path, subject: &str) -> Vec<PathBuf> {
        let mut paths = vec![corr.join("adjusted_matrix.h5")];
        paths.extend(self.names.iter().map(|name| corr.join(subject).join(name)));
        paths
    }
    pub fn outputs(&self, corr: &Path, manifest: PathBuf, subject: &str) -> Vec<PathBuf> {
        let mut paths = self.data(corr, subject);
        if self.residualize {
            paths.push(corr.join("model_design.json"));
        }
        if self.modules {
            paths.push(corr.join(subject).join("module_fgsea_manifest.json"));
        }
        paths.push(manifest);
        paths
    }
    pub fn required(&self, paths: &ProjectPaths, subject: &str) -> Vec<PathBuf> {
        self.outputs(
            &paths.corr_dir,
            paths.manifest_path("corr", subject),
            subject,
        )
    }
}
