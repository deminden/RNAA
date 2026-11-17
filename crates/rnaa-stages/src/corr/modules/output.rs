//! Module tables expose full membership and scores independently of report limits.
pub(super) use super::super::io_budget::OutputBudget;
use super::{super::io_budget::BudgetedOutput, graph::Module, pca::ModuleScore};
use anyhow::Result;
use csv::{Writer, WriterBuilder};
use rnaa_formats::matrix::MatrixData;
use rsfgsea::prelude::EnrichmentResult;
use std::{
    fs::File,
    path::{Path, PathBuf},
};

type Table<'a> = Writer<BudgetedOutput<'a, File>>;
pub(super) struct Tables<'a> {
    top: Table<'a>,
    membership: Table<'a>,
    scores: Table<'a>,
    ranking: Table<'a>,
    enrichment: Table<'a>,
    over_representation: Table<'a>,
    /// Preranked rows wait here until the global adjustment is known.
    enrichment_scratch: Writer<File>,
    enrichment_scratch_path: tempfile::TempPath,
    enrichment_p: Vec<f64>,
    pub paths: Vec<PathBuf>,
}
impl<'a> Tables<'a> {
    pub fn open(
        directory: &Path,
        samples: &[String],
        budget: &OutputBudget,
        check: &'a (dyn Fn() -> Result<()> + Sync),
    ) -> Result<Self> {
        let names = [
            "modules_top_genes.tsv",
            "module_membership.tsv",
            "module_eigengenes.tsv",
            "module_t_values.tsv",
            "module_fgsea.tsv",
            "module_ora.tsv",
        ];
        let paths = names
            .iter()
            .map(|name| directory.join(name))
            .collect::<Vec<_>>();
        let mut top = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[0])?, check));
        let mut membership = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[1])?, check));
        let mut scores = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[2])?, check));
        let mut ranking = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[3])?, check));
        let mut enrichment = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[4])?, check));
        let mut over_representation = WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(&paths[5])?, check));
        let (scratch, enrichment_scratch_path) =
            tempfile::NamedTempFile::new_in(directory)?.into_parts();
        let enrichment_scratch = WriterBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_writer(scratch);
        top.write_record([
            "module_id",
            "module_size",
            "gene",
            "rank_in_module",
            "connectivity",
        ])?;
        membership.write_record([
            "module_id",
            "module_size",
            "gene",
            "rank_in_module",
            "connectivity",
        ])?;
        scores
            .write_record(std::iter::once("module_id").chain(samples.iter().map(String::as_str)))?;
        ranking.write_record(["module_id", "gene", "spearman_r", "t_value"])?;
        enrichment.write_record([
            "module_id",
            "module_size",
            "pathway",
            "pathway_size",
            "es",
            "nes",
            "p_value",
            "padj",
            "log2err",
            "leading_edge_size",
            "padj_global",
        ])?;
        over_representation.write_record([
            "module_id",
            "module_size",
            "pathway",
            "pathway_size",
            "overlap",
            "expected",
            "fold_enrichment",
            "p_value",
            "padj",
        ])?;
        Ok(Self {
            top,
            membership,
            scores,
            ranking,
            enrichment,
            over_representation,
            enrichment_scratch,
            enrichment_scratch_path,
            enrichment_p: Vec::new(),
            paths,
        })
    }
    pub fn module(
        &mut self,
        id: &str,
        module: &Module,
        matrix: &MatrixData,
        score: &ModuleScore,
        report_top: usize,
    ) -> Result<()> {
        for (rank, &(gene, connectivity)) in module.ranked.iter().enumerate() {
            let record = [
                id.to_string(),
                module.members.len().to_string(),
                matrix.row_ids[gene].clone(),
                (rank + 1).to_string(),
                connectivity.to_string(),
            ];
            self.membership.write_record(&record)?;
            if rank < report_top {
                self.top.write_record(&record)?;
            }
        }
        self.scores.write_field(id)?;
        for value in &score.values {
            self.scores.write_field(value.to_string())?;
        }
        self.scores.write_record(std::iter::empty::<&str>())?;
        Ok(())
    }
    pub fn rank(&mut self, id: &str, gene: &str, r: f64, score: f64) -> Result<()> {
        self.ranking
            .write_record([id, gene, &r.to_string(), &score.to_string()])?;
        Ok(())
    }
    pub fn enrichment(
        &mut self,
        id: &str,
        size: usize,
        results: &[EnrichmentResult],
    ) -> Result<()> {
        for item in results {
            self.enrichment_p.push(item.p_value);
            self.enrichment_scratch.write_record([
                id,
                &size.to_string(),
                item.pathway_name.as_str(),
                &item.size.to_string(),
                &item.es.to_string(),
                &item.nes.unwrap_or(f64::NAN).to_string(),
                &item.p_value.to_string(),
                &item.padj.unwrap_or(f64::NAN).to_string(),
                &item.log2err.unwrap_or(f64::NAN).to_string(),
                &item.leading_edge.len().to_string(),
            ])?;
        }
        Ok(())
    }
    /// Write the preranked table with its global adjustment and the
    /// over-representation table (`tests` module-by-pathway tests in total).
    pub fn finish(
        mut self,
        hits: &[super::ora::Hit],
        tests: usize,
        names: &[&str],
        sizes: &[usize],
        index: &super::ora::Index,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<PathBuf>> {
        self.enrichment_scratch.flush()?;
        drop(self.enrichment_scratch);
        let global = super::ora::benjamini_hochberg(&self.enrichment_p, self.enrichment_p.len());
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_path(&self.enrichment_scratch_path)?;
        let mut record = csv::StringRecord::new();
        let mut row = 0;
        while reader.read_record(&mut record)? {
            if row % 1024 == 0 {
                check()?;
            }
            let padj = global
                .get(row)
                .ok_or_else(|| anyhow::anyhow!("module enrichment scratch has extra rows"))?;
            for field in &record {
                self.enrichment.write_field(field)?;
            }
            self.enrichment.write_field(padj.to_string())?;
            self.enrichment.write_record(std::iter::empty::<&str>())?;
            row += 1;
        }
        if row != global.len() {
            anyhow::bail!("module enrichment scratch lost rows");
        }
        let p = hits.iter().map(|hit| hit.p_value).collect::<Vec<_>>();
        let padj = super::ora::benjamini_hochberg(&p, tests);
        for (hit, padj) in hits.iter().zip(&padj) {
            let module = hit.module as usize;
            let expected = index.expected(hit.pathway, sizes[module]);
            self.over_representation.write_record([
                &format!("M{:04}", module + 1),
                &sizes[module].to_string(),
                names[hit.pathway as usize],
                &index.size(hit.pathway).to_string(),
                &hit.overlap.to_string(),
                &expected.to_string(),
                &(hit.overlap as f64 / expected).to_string(),
                &format!("{:e}", hit.p_value),
                &format!("{padj:e}"),
            ])?;
        }
        self.over_representation.flush()?;
        self.top.flush()?;
        self.membership.flush()?;
        self.scores.flush()?;
        self.ranking.flush()?;
        self.enrichment.flush()?;
        Ok(self.paths)
    }
}
