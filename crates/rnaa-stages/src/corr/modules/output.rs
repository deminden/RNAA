//! Module tables expose full membership and scores independently of report limits.
pub(super) use super::super::io_budget::OutputBudget;
use super::{
    super::io_budget::{BudgetedOutput, tsv_writer},
    graph::Module,
};
use anyhow::Result;
use csv::Writer;
use rnaa_analysis::module_pca::ModuleScore;
use rnaa_storage::Fence;
use rnaa_storage::model::{ArtifactKind, StageOutput};
use rsfgsea::prelude::EnrichmentResult;
use std::{fs::File, path::Path};

pub const MODULE_TABLES: [(ArtifactKind, &str); 6] = [
    (ArtifactKind::CorrModules, "modules_top_genes.tsv"),
    (ArtifactKind::CorrModules, "module_membership.tsv"),
    (ArtifactKind::CorrModules, "module_eigengenes.tsv"),
    (ArtifactKind::EnrichmentTable, "module_t_values.tsv"),
    (ArtifactKind::EnrichmentTable, "module_fgsea.tsv"),
    (ArtifactKind::EnrichmentTable, "module_ora.tsv"),
];

type Table<'a> = Writer<BudgetedOutput<'a, File>>;
pub(super) struct Tables<'a> {
    top: Table<'a>,
    membership: Table<'a>,
    scores: Table<'a>,
    ranking: Table<'a>,
    enrichment: Table<'a>,
    over_representation: Table<'a>,
    /// Preranked rows wait here until the global adjustment is known.
    enrichment_scratch: Table<'a>,
    enrichment_scratch_path: tempfile::TempPath,
    enrichment_p: Vec<f64>,
    outputs: [StageOutput; 6],
    fence: &'a Fence<'a>,
}
impl<'a> Tables<'a> {
    pub fn open(
        directory: &Path,
        samples: &[String],
        budget: &OutputBudget,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        let outputs = MODULE_TABLES.map(|(kind, name)| (kind, directory.join(name)));
        let [
            top_path,
            membership_path,
            scores_path,
            ranks_path,
            enrichment_path,
            ora_path,
        ] = outputs.each_ref().map(|(_, path)| path);
        let open_table = |path: &Path| -> Result<Table<'a>> {
            Ok(tsv_writer(budget.writer_fenced(File::create(path)?, fence)))
        };
        let mut top = open_table(top_path)?;
        let mut membership = open_table(membership_path)?;
        let mut scores = open_table(scores_path)?;
        let mut ranking = open_table(ranks_path)?;
        let mut enrichment = open_table(enrichment_path)?;
        let mut over_representation = open_table(ora_path)?;
        let (scratch, enrichment_scratch_path) =
            tempfile::NamedTempFile::new_in(directory)?.into_parts();
        let enrichment_scratch = tsv_writer(budget.writer_fenced(scratch, fence));
        let member_header = [
            "module_id",
            "module_size",
            "gene",
            "rank_in_module",
            "connectivity",
        ];
        top.write_record(member_header)?;
        membership.write_record(member_header)?;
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
            outputs,
            fence,
        })
    }
    pub fn module(
        &mut self,
        id: &str,
        module: &Module,
        genes: &[String],
        score: &ModuleScore,
        report_top: usize,
    ) -> Result<()> {
        for (rank, &(gene, connectivity)) in module.ranked.iter().enumerate() {
            self.fence.check()?;
            let record = [
                id.to_string(),
                module.members.len().to_string(),
                genes[gene].clone(),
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
            self.fence.check()?;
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
            self.fence.check()?;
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
    ) -> Result<Vec<StageOutput>> {
        self.enrichment_scratch.flush()?;
        drop(self.enrichment_scratch);
        self.fence.poll()?;
        let global = super::ora::benjamini_hochberg(&self.enrichment_p, self.enrichment_p.len());
        self.fence.poll()?;
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_path(&self.enrichment_scratch_path)?;
        let mut record = csv::StringRecord::new();
        let mut row = 0;
        while reader.read_record(&mut record)? {
            self.fence.check()?;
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
        self.fence.poll()?;
        for (hit, padj) in hits.iter().zip(&padj) {
            self.fence.check()?;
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
        Ok(Vec::from(self.outputs))
    }
}
