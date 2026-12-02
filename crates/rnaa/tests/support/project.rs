//! Project and catalog fixtures used by the CLI integration suite.
use super::{commands::success, native::gzip, tables::read_count_table};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, LibraryLayout, ManifestArtifact, ProjectConfig,
    ProjectPaths, RunRecord, RunState,
};
use std::{collections::BTreeMap, fmt::Write as _, fs, path::Path};

pub struct TestProject {
    pub paths: ProjectPaths,
    pub db: Database,
    pub config: ProjectConfig,
}

pub fn temporary_project(
    setup: impl FnOnce(&Path) -> (ProjectPaths, Database),
) -> (tempfile::TempDir, ProjectPaths, Database) {
    let temp = tempfile::tempdir().unwrap();
    let (paths, db) = setup(temp.path());
    (temp, paths, db)
}

pub fn write_reference_sources(root: &Path, config: &mut ProjectConfig, fasta: &str, gtf: &str) {
    let cdna_path = root.join("source.fa");
    let gtf_path = root.join("source.gtf");
    fs::write(&cdna_path, fasta).unwrap();
    fs::write(&gtf_path, gtf).unwrap();
    config.refs.custom_cdna = cdna_path.display().to_string();
    config.refs.custom_gtf = gtf_path.display().to_string();
}

impl TestProject {
    pub fn new(root: &Path) -> Self {
        success(root, &["init"]);
        Self::open(root)
    }

    pub fn open(root: &Path) -> Self {
        let paths = ProjectPaths::new(root);
        let db = Database::open(root).unwrap();
        let config = ProjectConfig::load(&paths.config_path).unwrap();
        Self { paths, db, config }
    }

    pub fn with_design(mut self, design: &str) -> Self {
        self.config.deseq2.design = design.into();
        self.config.corr.model = design.into();
        self
    }

    pub fn with_runs(
        self,
        count: usize,
        study: &str,
        state: RunState,
        customize: impl Fn(&mut RunRecord),
    ) -> Self {
        let runs = (1..=count)
            .map(|index| {
                let accession = format!("RUN{index}");
                let mut run = run_record(self.db.project_id(), study, &accession, state);
                customize(&mut run);
                run
            })
            .collect::<Vec<_>>();
        self.db.upsert_runs(&runs).unwrap();
        self
    }

    /// Write the synthetic sources used to build a small local reference.
    pub fn with_reference_sources(mut self, count: usize) -> Self {
        let transcripts = [
            ("tx1", "G1", "Gene1", "ACGTACGTACGT"),
            ("tx2", "G2", "Gene2", "TTTTAACCGG"),
        ];
        let mut fasta = String::new();
        let mut genes = String::new();
        for (i, (transcript, gene, name, sequence)) in transcripts[..count].iter().enumerate() {
            let start = 100 * i + 1;
            let end = start + 99;
            writeln!(fasta, ">{transcript}\n{sequence}").unwrap();
            writeln!(genes, "chr1\tsrc\ttranscript\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; gene_name \"{name}\"; gene_biotype \"protein_coding\"; transcript_id \"{transcript}\";").unwrap();
        }
        let cdna = self.paths.root.join("test.cdna.fa.gz");
        let gtf = self.paths.root.join("test.gtf.gz");
        gzip(&cdna, fasta);
        gzip(&gtf, genes);
        self.config.resources.pool_root = self.paths.root.join("resources").display().to_string();
        self.config.refs.custom_cdna = cdna.display().to_string();
        self.config.refs.custom_gtf = gtf.display().to_string();
        save_config(&self.paths, &self.db, &self.config);

        self
    }

    /// Write two-gene normalization fixtures with one row per run in accession order.
    pub fn with_mock_counts(self, counts: &[[usize; 2]], source: &str) -> Self {
        let runs = self.db.list_runs().unwrap();
        assert_eq!(runs.len(), counts.len());
        for (run, &[first, second]) in runs.iter().zip(counts) {
            let accession = &run.run_accession;
            let directory = self.paths.quant_run_dir(accession);
            fs::create_dir_all(&directory).unwrap();
            fs::write(
                directory.join("abundance.tsv"),
                format!("target_id\tlength\teff_length\test_counts\ttpm\ntx1\t12\t10\t{first}\t400000\ntx2\t10\t8\t{second}\t600000\n"),
            )
            .unwrap();
        }
        declare_external_counts(&self.paths, &self.db, source);
        self
    }

    /// Populate synthetic abundance tables and their declared reference from a count TSV.
    pub fn with_counts(mut self, counts: &[u8]) -> Self {
        let Self { paths, db, config } = &mut self;
        let root = &paths.root;
        let (samples, rows) = read_count_table(counts);
        let names = rows
            .iter()
            .map(|row| format!("t{}.1|{}.1|label|", &row[0], &row[0]))
            .collect::<Vec<_>>();
        let mut fasta = String::new();
        let mut gtf = String::new();
        for row in &rows {
            let gene = &row[0];
            fasta.push_str(&format!(
                ">t{gene}.1|{gene}.1|label|\n{}\n",
                "ACGT".repeat(250)
            ));
            gtf.push_str(&format!("chr1\tsynthetic\ttranscript\t1\t1000\t.\t+\t.\tgene_id \"{gene}.1\"; transcript_id \"t{gene}.1\"; gene_name \"Symbol{gene}\"; gene_type \"protein_coding\";\n"));
        }
        let cdna = root.join("synthetic.fa.gz");
        let annotation = root.join("synthetic.gtf.gz");
        gzip(&cdna, &fasta);
        gzip(&annotation, &gtf);
        config.resources.pool_root = root.join("resources").display().to_string();
        config.resources.disk_headroom_mb = 64;
        config.refs.custom_cdna = cdna.display().to_string();
        config.refs.custom_gtf = annotation.display().to_string();
        config.corr.threads = 1;
        save_config(paths, db, config);
        register_count_samples(paths, db, &samples, RunState::QuantDone);
        let target_names = names.iter().map(String::as_str).collect::<Vec<_>>();
        let lengths = vec![1000_u32; rows.len()];
        for (column, sample) in samples.iter().enumerate() {
            let directory = paths.quant_run_dir(sample);
            fs::create_dir_all(&directory).unwrap();
            let counts = rows
                .iter()
                .map(|row| row[column + 1].parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let library = counts.iter().sum::<f64>();
            let result = kallistors::quant::QuantResult {
                tpm: counts.iter().map(|value| value / library * 1e6).collect(),
                est_counts: counts,
                eff_lengths: vec![100.0; rows.len()],
                post_bias: None,
            };
            kallistors::quant::write_abundance_tsv_from_parts(
                &directory.join("abundance.tsv"),
                &target_names,
                &lengths,
                &result,
            )
            .unwrap();
        }
        declare_external_counts(paths, db, "deterministic simulated abundance fixture");
        self
    }

    pub fn parts(self) -> (ProjectPaths, Database) {
        (self.paths, self.db)
    }

    pub fn parts_with_config(self) -> (ProjectPaths, Database, ProjectConfig) {
        (self.paths, self.db, self.config)
    }
}

fn declare_external_counts(paths: &ProjectPaths, db: &Database, source: &str) {
    // Reference publication measures whole-process RSS. Build through the CLI
    // in its own process so unrelated fixtures do not consume its allowance.
    success(&paths.root, &["refs", "prepare"]);
    let reference = db.selected_reference().unwrap().unwrap();
    let runs = db.list_runs().unwrap();
    rnaa_ingest::quant::declare_external_quant_batch(
        runs.iter().map(|run| {
            let id = run.run_accession.as_str();
            (id, paths.quant_run_dir(id))
        }),
        Path::new(&reference.index.path),
        source,
    )
    .unwrap();
}

pub fn declare_run_abundance(db: &Database, run: &str, directory: &Path, source: &str) {
    let reference = db.selected_reference().unwrap().unwrap();
    rnaa_ingest::quant::declare_external_quant_batch(
        [(run, directory)],
        Path::new(&reference.index.path),
        source,
    )
    .unwrap();
}

/// Write a metadata column declaration as a user edit to the project file.
pub fn declare_metadata_column(
    paths: &ProjectPaths,
    name: &str,
    kind: rnaa_storage::metadata::ColumnType,
) -> ProjectConfig {
    edit_project_config(paths, |config| {
        config
            .metadata
            .columns
            .insert(name.into(), rnaa_storage::metadata::ColumnSpec::new(kind));
    })
}

pub fn enable_shared_store(root: &Path) {
    let (paths, db, mut config) = TestProject::open(root).parts_with_config();
    config.storage.shared_root = root.join("shared").display().to_string();
    save_config(&paths, &db, &config);
}

pub fn save_config(paths: &ProjectPaths, db: &Database, config: &ProjectConfig) {
    config.save(&paths.config_path).unwrap();
    db.set_project_config(config).unwrap();
}

/// Simulate a user editing the on-disk configuration.
pub fn edit_project_config(
    paths: &ProjectPaths,
    edit: impl FnOnce(&mut ProjectConfig),
) -> ProjectConfig {
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    edit(&mut config);
    config.save(&paths.config_path).unwrap();
    config
}

/// Install fixture settings in both the file and the effective catalog configuration.
pub fn configure_project(
    paths: &ProjectPaths,
    db: &Database,
    edit: impl FnOnce(&mut ProjectConfig),
) -> ProjectConfig {
    let config = edit_project_config(paths, edit);
    db.set_project_config(&config).unwrap();
    config
}

pub fn mock_run_metadata(run: &mut RunRecord) {
    let accession = &run.run_accession;
    run.sample_accession = Some(format!("SAMP_{accession}"));
    run.experiment_accession = Some(format!("EXP_{accession}"));
    run.instrument_platform = Some("ILLUMINA".into());
    run.instrument_model = Some("TEST".into());
}

pub fn run_record(project: &str, study: &str, run: &str, state: RunState) -> RunRecord {
    RunRecord::new(project, study, run, LibraryLayout::Single, state)
}

/// Publish the first resolved cohort, leaving excluded runs in the catalog.
pub fn select_initial_cohort(db: &Database, excluded: &[&str]) {
    let selected: Vec<_> = db
        .list_runs()
        .unwrap()
        .into_iter()
        .filter(|run| !excluded.contains(&run.run_accession.as_str()))
        .collect();
    db.publish_resolved_cohort(
        &selected,
        &db.selector_contract().unwrap(),
        None,
        |_| Ok(()),
    )
    .unwrap();
}

pub fn register_count_samples(
    paths: &ProjectPaths,
    db: &Database,
    samples: &[String],
    state: RunState,
) {
    use std::fmt::Write as _;
    let mut sheet = String::from("run_accession\tcondition\n");
    for (column, sample) in samples.iter().enumerate() {
        let condition = if column < 4 { "A" } else { "B" };
        writeln!(sheet, "{sample}\t{condition}").unwrap();
        db.upsert_run(&RunRecord {
            sample_accession: Some(format!("BIO{column}")),
            metadata: BTreeMap::from([("condition".into(), condition.into())]),
            ..run_record(db.project_id(), "synthetic", sample, state)
        })
        .unwrap();
    }
    fs::write(paths.samplesheet_path(), sheet).unwrap();
}

pub fn artifact_record(
    project: &str,
    run: Option<&str>,
    kind: ArtifactKind,
    path: &Path,
) -> ArtifactRecord {
    let input = ManifestArtifact::snapshot(kind.as_str(), path).unwrap();
    ArtifactRecord::local(project, run, kind, input)
}
