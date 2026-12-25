//! Module admission rejects ambiguous inputs and unbounded requests before output.
use anyhow::Result;
use rnaa_analysis::module_pca::standardized_module_score;
use rnaa_stages::corr::{
    CorrelationLimits, ModuleGseaPlan, preflight_module_gsea, run_module_gsea,
};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectPaths, StageManifest,
    config::CorrModuleConfig,
    error::{Condition, condition},
    model::StageOutput,
};
use std::{fmt::Write as _, fs, path::PathBuf};

const PROJECT: &str = "module";

struct Fixture {
    _root: tempfile::TempDir,
    paths: ProjectPaths,
    matrix: PathBuf,
    params: CorrModuleConfig,
}

impl Fixture {
    fn new(genes: usize) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let matrix = root.path().join("input.tsv");
        let gmt = root.path().join("pathways.gmt");
        let mut data = String::from("gene_id\tsample1\tsample2\tsample3\tsample4\n");
        for i in 0..genes {
            writeln!(
                data,
                "G{i}\t{}\t{}\t{}\t{}",
                i % 7,
                (i * 3 + 1) % 11,
                (i * 5 + 7) % 13,
                (i * 11) % 17
            )?;
        }
        fs::write(&matrix, data)?;
        fs::write(&gmt, "PATH\tsynthetic\tG0\tG1\tG2\n")?;
        Ok(Self {
            _root: root,
            paths,
            matrix,
            params: CorrModuleConfig {
                gmt_path: gmt,
                top_genes: 1,
                min_module_size: 2,
                neighbors: 20,
                permutations: 100,
                seed: 42,
                pathway_min_size: 2,
                pathway_max_size: None,
                community_resolution: None,
                simple_permutations: false,
            },
        })
    }

    fn plan(
        &self,
        limits: CorrelationLimits,
        threads: usize,
        df: Option<usize>,
    ) -> Result<ModuleGseaPlan> {
        preflight_module_gsea(
            &ManifestArtifact::snapshot("ADJUSTED_MATRIX", &self.matrix)?,
            &ManifestArtifact::snapshot("PATHWAYS", &self.params.gmt_path)?,
            &self.params,
            limits,
            threads,
            df,
            &Fence::never(),
        )
    }

    fn execute(&self, plan: &ModuleGseaPlan, fence: &Fence<'_>) -> Result<Vec<StageOutput>> {
        Ok(run_module_gsea(&self.paths, PROJECT, plan, None, fence)?.outputs)
    }

    fn run(&self, limits: CorrelationLimits, threads: usize) -> Result<Vec<StageOutput>> {
        self.execute(&self.plan(limits, threads, None)?, &Fence::never())
    }

    fn directory(&self) -> PathBuf {
        self.paths.corr_project_dir(PROJECT)
    }

    #[track_caller]
    fn assert_rejected(&self, limits: CorrelationLimits, threads: usize, expected: Condition) {
        let error = self.run(limits, threads).unwrap_err();
        assert_eq!(condition(&error), Some(expected), "{error:#}");
        assert!(!self.directory().exists());
    }
}

#[test]
fn malformed_or_nonoverlapping_pathways_fail_before_outputs() -> Result<()> {
    let fixture = Fixture::new(30)?;
    for gmt in [
        "bad\tline\n",
        "\tx\tG0\n",
        "PATH\tx\tG0\tG1\nPATH\tx\tG1\tG2\n",
        "PATH\tx\tG0\tG0\n",
        "PATH\tx\tG0\t\n",
        "\n",
        "PATH\tx\tUNKNOWN\n",
    ] {
        fs::write(&fixture.params.gmt_path, gmt)?;
        fixture.assert_rejected(CorrelationLimits::default(), 1, Condition::InvalidInput);
    }
    Ok(())
}

#[test]
fn a_narrow_gene_universe_fits_without_reserving_a_sample_square() -> Result<()> {
    let fixture = Fixture::new(30)?;
    let mut table = String::from("gene_id");
    for sample in 0..1024 {
        write!(table, "\tS{sample}")?;
    }
    for gene in 0..30 {
        write!(table, "\nG{gene}")?;
        for sample in 0..1024 {
            write!(table, "\t{}", (gene * 37 + sample * 13) % 103)?;
        }
    }
    table.push('\n');
    fs::write(&fixture.matrix, table)?;
    let plan = fixture.plan(
        CorrelationLimits {
            max_memory_mb: 80,
            ..Default::default()
        },
        1,
        None,
    )?;
    assert!(plan.memory_bytes() <= 80 * 1024 * 1024);
    Ok(())
}

#[test]
fn admitted_inputs_reject_changes_including_same_length_rewrites_before_output() -> Result<()> {
    let fence = &Fence::never();
    for change_matrix in [true, false] {
        let fixture = Fixture::new(30)?;
        let plan = fixture.plan(CorrelationLimits::default(), 1, None)?;
        let (path, replacement) = if change_matrix {
            (&fixture.matrix, b'H')
        } else {
            (&fixture.params.gmt_path, b'Q')
        };
        let original = fs::read(path)?;
        let offset = if change_matrix {
            original.iter().position(|byte| *byte == b'\n').unwrap() + 1
        } else {
            0
        };
        let mut changed = original.clone();
        changed[offset] = replacement;
        fs::write(path, changed)?;
        let error = fixture.execute(&plan, fence).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{error:#}"
        );
        assert!(!fixture.directory().exists());
        fs::write(path, original)?;
        assert!(!fixture.execute(&plan, fence)?.is_empty());
    }
    Ok(())
}

#[test]
fn cancellation_after_staging_preserves_the_previous_module_tables_and_manifest() -> Result<()> {
    let fixture = Fixture::new(30)?;
    let directory = fixture.directory();
    let plan = fixture.plan(CorrelationLimits::default(), 1, Some(1))?;
    let outputs = fixture.execute(&plan, &Fence::never())?;
    let manifest_name = "module_fgsea_manifest.json";
    let manifest: StageManifest =
        serde_json::from_slice(&fs::read(directory.join(manifest_name))?)?;
    assert_eq!(manifest.schema_version, 1);
    for artifacts in [&manifest.input_artifacts, &manifest.output_artifacts] {
        assert!(!artifacts.is_empty());
        for artifact in artifacts {
            assert!(artifact.matches_file()?, "{}", artifact.path);
        }
    }
    assert_eq!(manifest.parameters["t_degrees_of_freedom"], 1);
    assert_eq!(manifest.output_artifacts.len() + 1, outputs.len());
    let originals = outputs
        .iter()
        .map(|(_, path)| fs::read(path))
        .collect::<std::io::Result<Vec<_>>>()?;

    let probe = || {
        for entry in fs::read_dir(&directory)? {
            let entry = entry?;
            if entry.file_type()?.is_dir() && entry.path().join(manifest_name).is_file() {
                return Err(Condition::Cancelled.into());
            }
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::from_secs(3600));
    fence.poll()?;
    let error = fixture.execute(&plan, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled), "{error:#}");
    for ((_, path), original) in outputs.iter().zip(originals) {
        assert_eq!(fs::read(path)?, original);
    }
    assert_eq!(fs::read_dir(&directory)?.count(), outputs.len());
    Ok(())
}

#[test]
fn options_are_rejected_instead_of_silently_clamped() -> Result<()> {
    use Condition::{InvalidConfiguration, InvalidInput};
    let mut fixture = Fixture::new(30)?;
    let base = fixture.params.clone();
    let mut reject = |set: fn(&mut CorrModuleConfig), expected| {
        fixture.params = base.clone();
        set(&mut fixture.params);
        fixture.assert_rejected(CorrelationLimits::default(), 1, expected);
    };
    reject(|params| params.top_genes = 0, InvalidConfiguration);
    reject(|params| params.min_module_size = 1, InvalidConfiguration);
    reject(|params| params.min_module_size = 31, InvalidInput);
    reject(|params| params.permutations = 99, InvalidConfiguration);
    reject(|params| params.pathway_min_size = 0, InvalidConfiguration);
    reject(
        |params| params.pathway_max_size = Some(1),
        InvalidConfiguration,
    );
    reject(|params| params.pathway_max_size = Some(30), InvalidInput);
    Ok(())
}

#[test]
fn graph_pca_permutation_and_output_estimates_are_checked_before_work() -> Result<()> {
    use Condition::{InvalidConfiguration, ResourceRefused};
    let mut fixture = Fixture::new(1000)?;
    let reject = |set: fn(&mut CorrelationLimits), expected| {
        let mut limits = CorrelationLimits::default();
        set(&mut limits);
        fixture.assert_rejected(limits, 1, expected);
    };
    reject(|limits| limits.max_memory_mb = 1, ResourceRefused);
    reject(|limits| limits.max_output_mb = 1, ResourceRefused);
    reject(|limits| limits.block_rows = 0, InvalidConfiguration);
    fixture.params.permutations = usize::MAX;
    fixture.assert_rejected(CorrelationLimits::default(), 2, ResourceRefused);
    Ok(())
}

#[test]
fn bounded_graph_keeps_only_neighbors_and_reports_full_membership() -> Result<()> {
    let fixture = Fixture::new(257)?;
    let outputs = fixture.run(
        CorrelationLimits {
            block_rows: 7,
            ..Default::default()
        },
        2,
    )?;
    let manifest: StageManifest = serde_json::from_slice(&fs::read(&outputs.last().unwrap().1)?)?;
    let stats = &manifest.parameters["graph_statistics"];
    // Tiles span block_rows rows and at most every gene as columns.
    assert!(stats["peak_tile_entries"].as_u64().unwrap() <= 7 * 257);
    assert!(stats["retained_neighbors"].as_u64().unwrap() <= 257 * 20);
    assert_eq!(manifest.parameters["threads"], 2);
    let directory = fixture.directory();
    let membership = fs::read_to_string(directory.join("module_membership.tsv"))?;
    let top = fs::read_to_string(directory.join("modules_top_genes.tsv"))?;
    assert!(membership.lines().count() > top.lines().count());
    Ok(())
}

#[test]
fn pca_rejects_constants_nonfinite_and_wrong_dimensions() {
    for rows in [
        vec![],
        vec![vec![1.0, 2.0, 3.0]],
        vec![vec![1.0, 2.0], vec![2.0, 3.0]],
        vec![vec![1.0, 2.0, 3.0], vec![1.0, 1.0, 1.0]],
        vec![vec![1.0, 2.0, 3.0], vec![1.0, f64::NAN, 2.0]],
        vec![vec![1.0, 2.0, 3.0], vec![1.0, 2.0]],
    ] {
        assert!(standardized_module_score(&rows, &Fence::never()).is_err());
    }
}
