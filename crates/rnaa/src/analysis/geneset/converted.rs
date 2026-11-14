use super::*;
use crate::analysis::converted_matrix::{self, Operation};
use rnaa_stages::{
    corr::{
        preflight_gene_selection_read_source_checked, select_genes_read_source_with_plan_checked,
    },
    matrix_source::MatrixSource,
};

struct Selection<'a> {
    db: &'a Database,
    inputs: &'a [ManifestArtifact],
    spec: &'a str,
    output: PathBuf,
}
impl Operation for Selection<'_> {
    type Inspection = GeneSelectionPlan;
    type Plan = GeneSelectionPlan;
    type Output = (PathBuf, Option<ManifestArtifact>);
    fn label(&self) -> &'static str {
        "selection"
    }
    fn control_bytes(&self) -> Result<u64> {
        converted_matrix::control_bytes(&(self.inputs, self.spec, &self.output), self.db)
    }
    fn inspect(&self, source: MatrixSource<'_>) -> Result<Self::Inspection> {
        let checks = self.db.with_job_check_session()?;
        let annotation = if self.spec.trim().starts_with("biotype:") {
            let mut entries = self
                .inputs
                .iter()
                .filter(|input| input.kind == "ANNOTATION");
            let annotation = entries.next();
            if entries.next().is_some() {
                bail!("biotype selection has ambiguous annotation witnesses");
            }
            annotation
        } else {
            None
        };
        let plan =
            preflight_gene_selection_read_source_checked(source, annotation, self.spec, &|| {
                checks.check_job()
            })?
            .context("gene selection requires a plan")?;
        plan.verify_input_witnesses(self.inputs)?;
        Ok(plan)
    }
    fn planning_request(
        &self,
        _: &Self::Inspection,
        _: MatrixSource<'_>,
    ) -> Result<Option<ResourceRequest>> {
        Ok(None)
    }
    fn plan(&self, input: Self::Inspection, _: MatrixSource<'_>) -> Result<Self::Plan> {
        Ok(input)
    }
    fn execution_request(
        &self,
        plan: &Self::Plan,
        source: MatrixSource<'_>,
    ) -> Result<ResourceRequest> {
        plan.execution_request(source, &self.output)
    }
    fn execute(&self, plan: &Self::Plan, source: MatrixSource<'_>) -> Result<Self::Output> {
        let checks = self.db.with_job_check_session()?;
        let path = select_genes_read_source_with_plan_checked(
            plan,
            source,
            self.spec,
            &self.output,
            &|| checks.check_job(),
        )?;
        let witness = (path == self.output)
            .then(|| {
                ManifestArtifact::snapshot_checked("SELECTED_MATRIX", &path, || checks.check_job())
            })
            .transpose()?;
        Ok((path, witness))
    }
    fn retained_request(&self, _: &Self::Plan, _: &Self::Output) -> Result<ResourceRequest> {
        // The returned values are only paths/witnesses. A finished immutable
        // selected file occupies actual disk space, not future write promises.
        Ok(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: 128 * 1024,
            disks: vec![],
        })
    }
}

pub(super) fn try_select(
    paths: &ProjectPaths,
    matrix: &Path,
    spec: &str,
    resources: &ExecutionResources,
    db: &Database,
    inputs: &[ManifestArtifact],
) -> Result<Option<(PathBuf, Option<ManifestArtifact>)>> {
    let operation = Selection {
        db,
        inputs,
        spec,
        output: paths.corr_dir.join("selected_matrix.h5"),
    };
    let output = converted_matrix::run(&operation, matrix, resources, paths, db)?;
    Ok(output.map(|output| output.value))
}
